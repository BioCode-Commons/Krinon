#include "records.hpp"
#include "../sam/encode.hpp"

#include <algorithm>
#include <stdexcept>

namespace krinon::star2711b::chimeric {
namespace {

int representative(const CandidateSet& set) {
    const auto& a=set.candidates.front();
    const auto& b=set.candidates.back();
    if (a.blocks.front().mate!=a.blocks.back().mate) return 0;
    if (b.blocks.front().mate!=b.blocks.back().mate) return 1;
    if (a.blocks.front().mate!=b.blocks.front().mate) return -1;
    return a.metrics.score>b.metrics.score ? 0 : 1;
}

void hardClip(SamRecord& r,bool left) {
    if (r.cigar.empty()) return;
    auto& op=left ? r.cigar.front() : r.cigar.back();
    if (op.operation!='S') return;
    op.operation='H';
    const auto start=left ? 0 : r.sequence.size()-op.length;
    r.sequence.erase(start,op.length);
    if (r.quality!="*") r.quality.erase(start,op.length);
    if (left) r.read_origin+=op.length;
}

void supplementaryTag(SamRecord& r,const SamRecord& other) {
    auto sa=other.rname+","+std::to_string(other.position_1based)+((other.flag&16) ? ",-," : ",+,");
    for (const auto& op : other.cigar) {
        sa+=std::to_string(op.length);
        sa+=op.operation;
    }
    sa+=","+std::to_string(other.mapq)+",";
    for (const auto& field : other.tags)
        if (field.tag==std::array{'N','M'}) sa+=field.encoded_value;
    sa+=';';
    r.tags.push_back({{'S','A'},'Z',std::move(sa)});
}

} // namespace

Records::Records(const Config& config,ReferenceView ref,const SamAttributes& attributes,
                 SamConfig sam,const std::string& prefix)
    : config_(config),reference_(ref),attributes_(attributes),sam_(std::move(sam)) {
    sam_.unmapped_within=false;
    attributes_.max_hits=UINT64_MAX;
    attributes_.filter=SamAttributes::ReferenceFilter::None;
    if (config_.separate) {
        file_.exceptions(std::ios::badbit|std::ios::failbit);
        file_.open(prefix+"Chimeric.out.sam");
        sam_tags_.emplace(attributes_,ref);
    }
    if (config_.within) {
        bam_attributes_=attributes_;
        auto& tags=bam_attributes_.tags;
        if (std::find(tags.begin(),tags.end(),"NM")==tags.end()) tags.push_back("NM");
        bam_tags_.emplace(bam_attributes_,ref);
    }
}

void Records::header(std::span<const std::byte> header) {
    if (config_.separate) file_.write(reinterpret_cast<const char*>(header.data()),header.size());
}

std::vector<SamRecord> Records::project(const RecordInput& input,const CandidateSet& set,
                                       int repr,bool primary,unsigned hit,unsigned count,bool bam) const {
    SelectionResult selection{};
    for (unsigned i=0;i<2;++i)
        selection.ordered.push_back({CandidateId{i},bam ? primary : (repr<0 || int(i)==repr),{},0});
    const FilterDecision decision{MappingClass::Multiple,UnmappedReason::None,-2};
    const auto id=input.single ? input.single->original.id : input.pair->original.id;
    auto projected=input.single ?
        input.se->projectSingle(*input.single,set,selection,decision,reference_,sam_,{},{},input.workspace) :
        input.pe->projectPair(*input.pair,set,selection,decision,reference_,
                              {sam_,false,bam,config_.outer_template},{},{},input.workspace);
    if (auto* e=std::get_if<Failure>(&projected)) throw std::runtime_error(e->message);
    auto rows=std::move(std::get<ProjectedOutput>(projected).records);
    const auto split=std::find_if(rows.begin(),rows.end(),[](const auto& r){return r.alignment_ordinal==1;});
    const std::size_t first[3]{0,std::size_t(split-rows.begin()),rows.size()};
    if (first[1]==0 || first[1]==rows.size()) throw std::runtime_error("missing chimeric arm");
    std::size_t anchor=0,supp=0;
    for (int i=0;i<2;++i) {
        const bool extra=repr>=0 && repr!=i;
        for (auto j=first[i];j<first[i+1];++j) {
            auto& r=rows[j];
            if (bam) {
                r.mapq=count>=5 ? 0 : count>=3 ? 1 : count==2 ? 3 : 255;
                r.tags[0].encoded_value=std::to_string(count);
                r.tags.push_back({{'c','h'},'A',"1"});
                if (extra) {
                    r.flag|=0x800;
                    supp=j;
                    if (config_.hard_clip) hardClip(r,bool(i)!=bool(set.candidates[i].orientation));
                } else if (r.mate==rows[first[1-i]].mate) anchor=j;
            }
            if (input.pair && first[i+1]-first[i]==1 && (!bam || extra || repr<0)) {
                auto k=first[1-i];
                if (rows[k].mate==r.mate && k+1<first[2-i]) ++k;
                const auto& mate=rows[k];
                r.flag=(r.flag & ~0x28u) | ((mate.flag&0x10)<<1);
                r.rnext=bam && mate.rname==r.rname ? "=" : mate.rname;
                r.mate_position_1based=mate.position_1based;
            }
        }
    }
    // While formatting MC and splice tags, HI still separates the two
    // segments. Only the final BAM treats them as a single chimeric hit.
    (bam ? *bam_tags_ : *sam_tags_).apply(id,rows);
    if (bam) {
        for (auto& r : rows) {
            r.alignment_ordinal=hit;
            for (auto& f : r.tags)
                if (f.tag==std::array{'H','I'}) f.encoded_value=std::to_string(hit+attributes_.hi_start);
        }
        if (repr>=0) {
            supplementaryTag(rows[anchor],rows[supp]);
            supplementaryTag(rows[supp],rows[anchor]);
        }
    }
    return rows;
}

void Records::write(const Search& search,const RecordInput& input,std::span<const Junction> hits,
                    const Junction& best,ProjectedOutput& output,bool merged) {
    if (config_.within) {
        output.records.clear();
        output.disposition={{true,bool(input.pair)},-1,false,true};
    }
    for (unsigned i=0;i<hits.size();++i) {
        const auto set=segments(search,hits[i],input,merged);
        const int repr=representative(set);
        if (config_.separate) {
            ProjectedOutput old{};
            old.records=project(input,set,repr,true,0,2,false);
            std::string sam;
            appendSamRecords(sam,old);
            std::lock_guard lock(mutex_);
            file_ << sam;
        }
        if (config_.within) {
            auto rows=project(input,set,repr,&best==&hits[i],i,hits.size(),true);
            for (auto& r : rows) output.records.push_back(std::move(r));
        }
    }
}

void Records::finish() {
    if (config_.separate) file_.close();
}

} // namespace krinon::star2711b::chimeric
