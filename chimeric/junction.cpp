#include "junction.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace krinon::star2711b::chimeric {
namespace {

Arm edge(const AlignmentCandidate* c,bool left) {
    const auto i=(c->orientation==Orientation::Forward)==left ? c->blocks.size()-1 : 0;
    return {c,i,c->blocks[i]};
}
std::int64_t position(const Arm& a,bool left) {
    const auto start=std::int64_t(a.tip.genome_start.value);
    return left==a.reverse() ? start-1 : start+std::int64_t(a.tip.length);
}

struct Bases {
    std::span<const BaseCode> reference;
    unsigned operator()(std::int64_t pos,bool reverse) const {
        if (pos<0 || std::uint64_t(pos)>=reference.size()) return 5;
        auto b=static_cast<unsigned>(reference[pos]);
        return reverse && b<4 ? 3-b : b;
    }
};

} // namespace

int scoreArm(const Search& s,const MappingRead& read,const Arm& arm,std::uint64_t* mismatches) {
    const auto& r=read.encoded[arm.source->original_read_orientation==Orientation::Forward ? 0 : 2];
    const auto& p=s.scoring;
    std::int64_t score=0;
    for (std::size_t i=0;i<arm.size();++i) {
        const auto& b=arm.block(i);
        const auto x=b.read_start.value,y=b.genome_start.value;
        if (x>r.size() || y>s.genome.size() || b.length>r.size()-x || b.length>s.genome.size()-y)
            return -1000000;
        for (std::uint64_t j=0;j<b.length;++j) {
            const auto a=r[x+j],g=s.genome[y+j];
            if (a<BaseCode::N && g<BaseCode::N) {
                score+=a==g ? 1 : -1;
                if (mismatches && a!=g) ++*mismatches;
            }
        }
        if (!i) continue;
        const auto& boundary=arm.source->boundaries[i-1];
        const auto& prev=arm.block(i-1);
        if (boundary.annotation==1) score+=p.sjdbScore;
        else if (boundary.kind==BoundaryKind::Insertion)
            score+=p.scoreInsOpen+p.scoreInsBase*std::int64_t(x-prev.read_start.value-prev.length);
        else if (boundary.kind==BoundaryKind::Deletion)
            score+=p.scoreDelOpen+p.scoreDelBase*std::int64_t(y-prev.genome_start.value-prev.length);
        else if (boundary.kind==BoundaryKind::Intron) {
            score+=p.scoreGap;
            auto motif=static_cast<unsigned>(boundary.motif);
            score+=!motif ? p.scoreGapNoncan : motif>4 ? p.scoreGapATAC : motif>2 ? p.scoreGapGCAG : 0;
        }
    }
    if (p.scoreGenomicLengthLog2scale) {
        const auto& last=arm.block(arm.size()-1);
        const auto length=last.genome_start.value+last.length-arm.block(0).genome_start.value;
        score+=std::ceil(std::log2(double(std::max<std::uint64_t>(length,1)))*p.scoreGenomicLengthLog2scale-0.5);
    }
    return static_cast<int>(score);
}

namespace {
// Compare the two genomic extensions in read order. The running difference
// is the gain from assigning the scanned prefix to the first segment.
bool split(const Search& search,Junction& j,unsigned strand) {
    auto& a=j.left;
    auto& b=j.right;
    const auto start=[&](const Arm& x) -> std::int64_t {
        return x.reverse() ? search.total-x.tip.read_start.value-x.tip.length : x.tip.read_start.value;
    };
    const auto first=start(a),second=start(b);
    const auto stop=second+std::int64_t(b.tip.length);
    if (stop<=first+1 || first<0 || std::uint64_t(stop)>search.read.encoded[0].size()) return false;
    const auto dirA=a.reverse() ? -1 : 1,dirB=b.reverse() ? -1 : 1;
    const auto posA=position(a,false)+dirA,posB=position(b,false)+dirB;
    const Bases base{search.genome};
    int gain=0,best=std::numeric_limits<int>::min();
    std::int64_t cut=first;
    for (auto r=first;r<stop-1;++r) {
        if (r-first==std::int64_t(search.first_length)) ++r;
        const auto read=static_cast<unsigned>(search.read.encoded[0][r]);
        const auto x=posA+(r-first)*dirA,y=posB+(r-second)*dirB;
        const auto lhs=base(x,a.reverse()),rhs=base(y,b.reverse());
        if (read>3 || (search.config.ban_n && (lhs>3 || rhs>3))) return false;
        gain+=(lhs==read)-(rhs==read);
        int motif=0;
        if (base(x+2*dirA,a.reverse())==3 && base(y-dirB,b.reverse())==0) {
            const auto donor=base(x+dirA,a.reverse());
            if (strand!=2 && donor==2 && rhs==2) motif=1;
            else if (strand!=1 && donor==1 && rhs==1) motif=2;
        }
        const int score=gain+(motif ? 0 : search.config.noncanonical);
        if (score>best || (score==best && motif)) {
            best=score;
            j.motif=motif;
            cut=r+1;
        }
    }
    if (cut<=first || cut>=stop) return false;
    auto resize=[](Arm& arm,std::uint64_t length,bool shift) {
        if (shift) {
            const auto delta=std::int64_t(arm.tip.length)-std::int64_t(length);
            if (delta<0 && (std::uint64_t(-delta)>arm.tip.read_start.value ||
                            std::uint64_t(-delta)>arm.tip.genome_start.value)) return false;
            arm.tip.read_start.value+=delta;
            arm.tip.genome_start.value+=delta;
        }
        arm.tip.length=length;
        return true;
    };
    if (!resize(a,cut-first,a.reverse()) || !resize(b,stop-cut,!b.reverse())) return false;
    j.donor=position(a,true);
    j.acceptor=position(b,false);
    for (int n=0;n<100;++n) {
        if (base(j.donor+n*dirA,a.reverse())!=base(j.acceptor+(n+1)*dirB,b.reverse())) break;
        ++j.right_repeat;
    }
    for (int n=0;n<100;++n) {
        if (base(j.donor-(n+1)*dirA,a.reverse())!=base(j.acceptor-n*dirB,b.reverse())) break;
        ++j.left_repeat;
    }
    return true;
}

} // namespace

bool Search::join(Segment x,Segment y,int score,Junction& j) const {
    auto order=[&](const AlignmentCandidate& c) {
        return c.original_read_orientation==Orientation::Forward ? c.read_start.value :
            total-c.read_start.value-c.read_length;
    };
    if (order(*x.source)>order(*y.source)) std::swap(x,y);
    j={edge(x.source,true),edge(y.source,false),0,0};
    auto& a=j.left;
    auto& b=j.right;
    if (a.tip.mate>b.tip.mate) return false;
    if (a.tip.mate<b.tip.mate) {
        j.donor=position(a,true);
        j.acceptor=position(b,false);
    } else {
        if (a.tip.length<config.overhang || b.tip.length<config.overhang) return false;
        if (!split(*this,j,std::max(x.strand,y.strand))) return false;
        const auto l=config.multiple ? 0 : j.left_repeat;
        const auto r=config.multiple ? 0 : j.right_repeat;
        if (a.tip.length<config.overhang+l || b.tip.length<config.overhang+r) return false;
    }
    if (!config.multiple) {
        if (!j.motif) score+=1+config.noncanonical;
        if (score<config.score_min || score+config.drop<possible) return false;
        const auto distance=(a.reverse() ? j.donor-j.acceptor : j.acceptor-j.donor)+1;
        const auto limit=j.motif<0 ? config.mate_gap_max : config.intron_max;
        if (a.reverse()==b.reverse() && a.source->chromosome.value==b.source->chromosome.value &&
            std::uint64_t(distance)<=limit) return false;
        j.score=score;
    } else {
        j.arm_scores[0]=scoreArm(*this,read,a,&j.mismatches[0]);
        j.arm_scores[1]=scoreArm(*this,read,b,&j.mismatches[1]);
        j.score=j.arm_scores[0]+j.arm_scores[1]+(j.motif ? 0 : config.noncanonical);
    }
    return true;
}

} // namespace krinon::star2711b::chimeric
