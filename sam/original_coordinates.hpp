#pragma once

#include <iosfwd>
#include "../reference/view.hpp"
#include "../selection/config.hpp"
#include "../selection/model.hpp"

namespace krinon::star2711b {

// Immutable. The owner keeps both reference leases alive until the last
// worker has projected its alignments and the output sinks are drained.
class OriginalCoordinates {
public:
    OriginalCoordinates(std::istream&, const ReferenceMetadata&,
                        ReferenceView, std::uint64_t minimum_intron);
    ReferenceView reference() const { return target_; }
    void project(const CandidateSet&, const SelectionResult&, const SelectionConfig&,
                 CandidateSet&, SelectionResult&, FilterDecision&) const;
private:
    struct Block { std::uint64_t start, length, original; };
    bool translate(const AlignmentCandidate&, AlignmentCandidate&) const;
    ReferenceView target_;
    std::uint64_t minimum_;
    bool diploid_;
    std::vector<Block> blocks_;
};

} // namespace krinon::star2711b
