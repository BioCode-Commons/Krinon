#include "junction.hpp"

#include <algorithm>

namespace krinon::star2711b::chimeric {
namespace {

Segment segment(const AlignmentCandidate& c,std::uint64_t total,std::uint64_t first) {
    auto lo=c.blocks.front().read_start.value;
    auto hi=c.blocks.back().read_start.value+c.blocks.back().length;
    const bool reverse=c.orientation==Orientation::Reverse;
    if (reverse) {
        std::swap(lo,hi);
        lo=total-lo;
        hi=total-hi;
    }
    const auto& motifs=c.metrics.intron_motif_counts;
    const bool defined=bool(motifs[1])!=bool(motifs[2]);
    const unsigned strand=!defined ? 0 : bool(motifs[1])!=reverse ? 1 : 2;
    return {&c,lo-(lo>first),hi-(hi>first+1),strand};
}

int combined(Segment a,Segment b,const Config& config,std::uint64_t first) {
    if (a.strand && b.strand && a.strand!=b.strand) return 0;
    if (a.begin>b.begin) std::swap(a,b);
    if (a.end<=b.begin && !(a.end<=first && b.begin>=first) && b.begin-a.end>config.read_gap) return 0;
    const auto overlap=a.end>b.begin ? a.end-b.begin : 0;
    const auto minimum=config.minimum+overlap+1;
    if (a.end<=a.begin+minimum || b.end<=b.begin+minimum) return 0;
    return a.source->metrics.score+b.source->metrics.score-int(overlap);
}

bool sharedBases(const AlignmentCandidate& a,const AlignmentCandidate& b) {
    for (std::size_t i=0,j=0;i<a.blocks.size() && j<b.blocks.size();) {
        const auto& x=a.blocks[i];
        const auto& y=b.blocks[j];
        const auto p=x.read_start.value,q=y.read_start.value;
        const auto end=p+x.length,stop=q+y.length;
        if (p<stop && q<end && x.genome_start.value-p==y.genome_start.value-q) return true;
        i+=end<=stop;
        j+=stop<=end;
    }
    return false;
}
} // namespace

bool Search::unique(Junction& output) const {
    const auto n=selection.candidate_count;
    if (n>config.main_limit && n!=2) return false;
    const auto& anchor=candidates.candidates[candidates.best->value];
    const auto& motifs=anchor.metrics.intron_motif_counts;
    if (anchor.read_length<config.minimum || motifs[0] || (motifs[1] && motifs[2])) return false;
    if (anchor.blocks.front().read_start.value<config.minimum &&
        anchor.blocks.back().read_start.value+anchor.blocks.back().length+config.minimum>total) return false;
    const auto first=segment(anchor,total,first_length);
    Segment second{};
    int best=0,runner_up=0;
    for (const auto& window : candidates.windows) {
        const auto& list=window.ordered;
        if (list.empty()) continue;
        const bool own=list.front().value==anchor.id.value;
        // Only the best hit of each other window competes with this one.
        for (std::size_t i=own ? 1 : 0;i<(own ? list.size() : 1);++i) {
            const auto& c=candidates.candidates[list[i].value];
            if (c.blocks.empty() || c.metrics.intron_motif_counts[0]) continue;
            const auto partner=segment(c,total,first_length);
            const auto score=combined(first,partner,config,first_length);
            if (score<=runner_up) continue;
            const auto redundant=i && second.source && sharedBases(*second.source,c);
            if (score>best) {
                if (!redundant) runner_up=best;
                best=score;
                second=partner;
            } else if (!redundant) runner_up=score;
        }
    }
    if (!second.source || best<config.score_min || best+config.drop<possible ||
        runner_up+config.separation>=best) return false;
    if (n>config.main_limit && std::none_of(selection.ordered.begin(),selection.ordered.end(),
        [&](const auto& a){return a.candidate.value==second.source->id.value;})) return false;
    return join(first,second,best,output);
}

std::vector<Junction> Search::multiple() const {
    int threshold=std::max({config.score_min,normal+1,possible-config.drop});
    std::vector<Segment> eligible;
    for (const auto& window : candidates.windows) for (auto id : window.ordered) {
        const auto& c=candidates.candidates[id.value];
        if (c.read_length<config.minimum || c.metrics.intron_motif_counts[0] || c.blocks.empty() ||
            c.metrics.score+normal<threshold) continue;
        eligible.push_back(segment(c,total,first_length));
    }
    std::vector<Junction> matches;
    int best=0;
    for (std::size_t i=0;i<eligible.size();++i) {
        const auto a=eligible[i];
        if (a.source->metrics.score+normal<threshold) continue;
        for (auto k=i+1;k<eligible.size();++k) {
            const auto b=eligible[k];
            if (a.source->metrics.score+b.source->metrics.score<threshold) continue;
            const auto score=combined(a,b,config,first_length);
            Junction hit;
            if (score<threshold || !join(a,b,score,hit) || hit.score<threshold) continue;
            if (hit.score>best) {
                best=hit.score;
                threshold=std::max(threshold,best-int(config.range));
            }
            matches.push_back(hit);
        }
    }
    std::erase_if(matches,[&](const Junction& j){return j.score<threshold;});
    if (!best || matches.size()>config.multiple) matches.clear();
    return matches;
}

} // namespace krinon::star2711b::chimeric
