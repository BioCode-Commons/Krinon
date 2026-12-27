#pragma once

#include "config.hpp"
#include "../selection/model.hpp"
#include "../reads/model.hpp"
#include "../stitching/score.hpp"

#include <span>

namespace krinon::star2711b::chimeric {

struct Segment {
    const AlignmentCandidate* source;
    std::uint64_t begin,end; // Half-open offsets along the concatenated mates in input order.
    unsigned strand;
};

// Only the block next to the breakpoint changes. Keep the source candidate
// intact for the ordinary alignment and for other possible partners.
struct Arm {
    const AlignmentCandidate* source;
    std::size_t edge;
    AlignmentBlock tip;
    const AlignmentBlock& block(std::size_t i) const { return i==edge ? tip : source->blocks[i]; }
    bool reverse() const { return source->orientation==Orientation::Reverse; }
    std::size_t size() const { return source->blocks.size(); }
};
struct Junction {
    Arm left,right;
    std::int64_t donor,acceptor;
    unsigned left_repeat=0,right_repeat=0;
    int motif=-1,score=0;
    std::array<int,2> arm_scores{};
    std::array<std::uint64_t,2> mismatches{};
};

struct Search {
    const Config& config;
    const ScoreConfig& scoring;
    std::span<const BaseCode> genome;
    const MappingRead& read;
    const CandidateSet& candidates;
    const SelectionResult& selection;
    std::uint64_t first_length,total;
    int normal,possible;

    bool join(Segment,Segment,int score,Junction&) const;
    bool unique(Junction&) const;
    std::vector<Junction> multiple() const;
};

int scoreArm(const Search&,const MappingRead&,const Arm&,std::uint64_t* mismatches=nullptr);

} // namespace krinon::star2711b::chimeric
