#include "records.hpp"

#include <algorithm>
#include <stdexcept>

namespace krinon::star2711b::chimeric {
namespace {

// Each chimeric arm is clipped independently to the two original mates.
// The resulting arms may share a mate, but only one can span both.
void projectArm(AlignmentCandidate& c,const MappingRead& pair,std::uint64_t total,
                const std::array<std::uint64_t,2>& offsets) {
    const bool reverse=c.orientation==Orientation::Reverse;
    auto blocks=std::move(c.blocks);
    auto boundaries=std::move(c.boundaries);
    c.blocks.clear();
    c.boundaries.clear();
    std::uint64_t origin=0;
    for (unsigned side=0;side<2;++side) {
        const unsigned m=side^reverse;
        const auto length=pair.mates[m].clipped_length;
        const auto start=reverse ? total-offsets[m]-length : offsets[m];
        bool first=true;
        for (std::size_t i=0;i<blocks.size();++i) {
            auto b=blocks[i];
            const auto lo=std::max(start,b.read_start.value);
            const auto hi=std::min(start+length,b.read_start.value+b.length);
            if (lo>=hi) continue;
            b.genome_start.value+=lo-b.read_start.value;
            b.read_start.value=origin+lo-start;
            b.length=hi-lo;
            b.mate=static_cast<MateId>(m);
            if (!first) c.boundaries.push_back(boundaries[i-1]);
            else if (!c.blocks.empty()) c.boundaries.push_back(AlignmentBoundary{BoundaryKind::MateGap});
            c.blocks.push_back(b);
            first=false;
        }
        origin+=length+1;
    }
}

void removeShortest(std::vector<AlignmentCandidate>& arms,const MappingRead& pair) {
    std::uint64_t length=UINT64_MAX,tie=0;
    std::size_t index=0;
    bool second=false;
    for (unsigned i=0;i<2;++i) {
        const auto& blocks=arms[i].blocks;
        if (blocks.empty() || blocks.front().mate==blocks.back().mate) return;
        std::uint64_t sizes[2]{};
        for (const auto& b : blocks) sizes[b.mate!=blocks.front().mate]+=b.length;
        const auto left=pair.mates[unsigned(blocks.front().mate)].original_length;
        for (unsigned k=0;k<2;++k) {
            auto pos=blocks[k].read_start.value;
            if (pos>left) pos=pair.budget.legacy_original_pair_length+1-pos;
            if (sizes[k]<length || (sizes[k]==length && pos>tie)) {
                length=sizes[k];
                tie=pos;
                index=i;
                second=k;
            }
        }
    }
    auto& c=arms[index];
    const auto gap=std::find_if(c.boundaries.begin(),c.boundaries.end(),
        [](const auto& b){return b.kind==BoundaryKind::MateGap;});
    const auto n=gap-c.boundaries.begin()+1;
    if (second) {
        c.blocks.resize(n);
        c.boundaries.resize(n-1);
    } else {
        c.blocks.erase(c.blocks.begin(),c.blocks.begin()+n);
        c.boundaries.erase(c.boundaries.begin(),gap+1);
    }
}
} // namespace

CandidateSet segments(const Search& search,const Junction& hit,const RecordInput& input,bool merged) {
    CandidateSet set{};
    set.candidates.reserve(2);
    for (const auto* arm : {&hit.left,&hit.right}) {
        auto& c=set.candidates.emplace_back(*arm->source);
        c.id=CandidateId{set.candidates.size()-1};
        c.blocks[arm->edge]=arm->tip;
        if (merged) projectArm(c,input.pair->mapping.view(),search.total,input.starts);
    }
    if (merged) removeShortest(set.candidates,input.pair->mapping.view());
    for (auto& c : set.candidates) {
        if (c.blocks.empty()) throw std::runtime_error("chimeric segment falls outside both mates");
        // The multimapping merged projection in STAR initializes AS and
        // nM to zero. The older algorithm explicitly recomputes them.
        c.metrics.score=0;
        c.metrics.mismatches=0;
        if (!merged && search.config.multiple) {
            c.metrics.score=hit.arm_scores[c.id.value];
            c.metrics.mismatches=hit.mismatches[c.id.value];
        } else if (!search.config.multiple) {
            const auto& read=merged ? input.pair->mapping.view() : search.read;
            c.metrics.score=scoreArm(search,read,Arm{&c,0,c.blocks.front()},&c.metrics.mismatches);
        }
    }
    return set;
}

} // namespace krinon::star2711b::chimeric
