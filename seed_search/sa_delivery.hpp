#pragma once

#include "interface.hpp"
#include <algorithm>
#include "../reference/genome.hpp"
#include "../index/suffix_array_index.hpp"

namespace krinon::star2711b {

// Native SA records are private to seed implementations and their transport.
struct SuffixSeedPiece {
    std::uint64_t read_start, length, direction, multiplicity;
    std::uint64_t sa_begin, sa_end; // Zero-based suffix ranks, both inclusive.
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

    // Both search backends consume the same maximal A/C/G/T runs. Positions
    // are half-open in the combined forward read, including the mate spacer.
    // Reuse split storage and leave cached pieces and prefix tables untouched.
    void findSplits(const MappingRead& read, const SeedConfig& config) {
        splits.clear();
        counters = {};
        map_marker = 0;
        const auto& bases = read.encoded[0];
        const auto length = read.budget.legacy_Lread;
        auto mate = MateId::First;
        std::uint64_t position = 0;
        while (position < length && splits.size() < config.maxNsplit) {
            const auto base = bases[position];
            if (base > BaseCode::T) {
                if (base == BaseCode::MateSpacer) mate = MateId::Second;
                ++position;
                continue;
            }
            const auto start = position;
            do { ++position; } while (position < length && bases[position] <= BaseCode::T);
            // Include runs shorter than seedSplitMin in this maximum.
            const auto size = position - start;
            counters.no_good_piece_length = std::max(counters.no_good_piece_length, size);
            if (size >= config.seedSplitMin)
                splits.push_back({{ReadOffset{start}, ReadOffset{position}}, mate});
        }
    }

    // Empty reads exit before this step. For nonempty reads priority matters
    // when both the minimum-length and split filters reject the same read.
    void setMappingMarker(std::uint64_t length, const SeedConfig& config) {
        if (length < config.outFilterMatchNmin) map_marker = legacy_marker::read_too_short;
        else if (splits.empty()) map_marker = legacy_marker::no_eligible_split;
        else if (!counters.all_alignments) map_marker = legacy_marker::no_seed_hits;
    }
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
