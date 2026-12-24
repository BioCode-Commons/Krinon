#pragma once

#include "interface.hpp"
#include "../reference/genome.hpp"
#include "../index/suffix_array_index.hpp"

namespace krinon::star2711b {

// Native SA records are private to seed implementations and their transport.
struct SuffixSeedPiece {
    std::uint64_t read_start, length, direction, multiplicity;
    std::uint64_t sa_begin, sa_end;
    std::uint32_t fragment;
    // A singleton may reuse the initial rank at a later text position.
    std::uint32_t sa_shift = 0;
};
static_assert(sizeof(SuffixSeedPiece) == 7 * sizeof(std::uint64_t));
struct SuffixSeedCounters {
    std::uint64_t all_alignments = 0, unique_alignments = 0, multiple_alignments = 0;
    std::uint64_t min_multimaps = 0, min_multimap_length = 0, max_unique_length = 0;
    std::uint64_t no_good_piece_length = 0;
};
struct SuffixSeedPrefix {
    std::uint64_t length = 0, begin = 0, end = 0;
};
struct SuffixSeedSearchResult {
    std::vector<SplitSegment> splits;
    std::vector<SuffixSeedPiece> pieces;
    SuffixSeedCounters counters;
    std::uint64_t map_marker = 0;
    // Native short-prefix tables, reused across splits and reads.
    std::vector<SuffixSeedPrefix> prefixes[2];
};

class ISuffixSeedSearch {
public:
    virtual ~ISuffixSeedSearch() = default;
    virtual Status search(const MappingRead&, SuffixSeedSearchResult&) const = 0;
};

// Bind two finders from the same plan and index for overlap refinement.
std::shared_ptr<const ISeedFinder> makeMergedSeedFinder(
    const std::shared_ptr<const ISeedFinder>& byte,
    const std::shared_ptr<const ISeedFinder>& star);

std::shared_ptr<const ISeedFinder> makeSuffixSeedFinder(
    std::shared_ptr<const SuffixArrayIndex>,
    std::shared_ptr<const GenomeReferenceData>,
    std::shared_ptr<const SeedSearchPlan>,
    std::unique_ptr<const ISuffixSeedSearch>, std::string backend_id);

} // namespace krinon::star2711b
