#pragma once

#include "sa_delivery.hpp"
#include "byte_seed_suffix.hpp"
#include "../index/krinon_extension.hpp"
#include "../index/sparse_uniqueness.hpp"

namespace krinon::star2711b {

class KrinonSeedSearch final : public ISuffixSeedSearch {
    struct Match { std::uint64_t length; SuffixInterval suffixes; };
public:
    KrinonSeedSearch(std::shared_ptr<const SuffixArrayIndex>,
        std::shared_ptr<const GenomeReferenceData>,
        std::shared_ptr<const KrinonSearchExtension>, SeedConfig);
    Status search(const MappingRead&, SuffixSeedSearchResult&) const override;
    // Complete merged-read delivery in each query's original SA order.
    Status searchOrdered(const MappingRead&, SuffixSeedSearchResult&) const;
    // The occurrence source owns this state together with its native result.
    // Reuse requires exclusive access to both, from the same bound finder.
    struct FirstMateCache {
        std::vector<BaseCode> sequence;
        std::uint64_t spacing = 0;
        std::size_t piece_count = 0;
        std::optional<unsigned> paired_bins; // Empty for complete delivery.
        std::uint64_t omitted = 0;
        SuffixSeedCounters counters;
        bool valid = false;
#ifndef KRINON_RECHECK_SECOND_MATE
        std::vector<BaseCode> second;
        Match initial[2]{};
        bool ready[2]{};
#endif
    };
    Status searchImpl(const MappingRead&, SuffixSeedSearchResult&, bool for_single_windows,
                      FirstMateCache* = nullptr, std::optional<unsigned> paired_bins = {}) const;
    const SeedConfig& config() const noexcept { return config_; }
private:

    template<bool Ordered>
    Status searchKernel(const MappingRead&, SuffixSeedSearchResult&, bool for_single_windows,
                        FirstMateCache*, std::optional<unsigned> paired_bins) const;
    bool store(SuffixSeedSearchResult&, Match,
                 std::uint64_t, unsigned, MateId, std::uint64_t piece_limit,
                 unsigned sa_shift = 0) const;
    void preparePrefixes(Match, std::uint64_t, std::uint64_t,
                         std::span<SuffixSeedPrefix>) const;
    struct Occurrence { std::uint64_t position, length; };
    Match longest(std::span<const BaseCode>, Occurrence known_hit = {},
                  std::uint64_t* adjacent_lcp_bound = nullptr) const;
    struct EndpointLengths { unsigned left = 0, right = 0; };
    inline Match probeRow(std::span<const BaseCode>, Occurrence, std::uint64_t bucket_code,
                          SuffixInterval& domain, SuffixInterval& search, std::uint64_t& known,
                          EndpointLengths& exact, std::uint64_t* adjacent_lcp_bound) const;
    Match expandMatch(std::uint64_t best_length, std::uint64_t best_rank,
                      SuffixInterval domain, std::uint64_t known) const;
    std::shared_ptr<const SuffixArrayIndex> index_;
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const KrinonSearchExtension> extension_;
    SeedConfig config_;
    // A null genome_ selects the original reference for both strands.
    // The copied layout can still share just the ordinary forward strand.
    template<bool ranked>
    detail::ByteSeedSuffix mapText(std::uint64_t position) const noexcept {
        if (genome_) {
            return {position < shared_length_ ? forward_ + position
                                              : genome_.get() + (position - shared_length_), false};
        }
        const auto synthetic_begin = 2 * shared_length_ + 40;
        if (position < synthetic_begin)
            return detail::sharedSeedSuffix<ranked>(forward_, shared_length_, position);
        return detail::sharedSeedSuffix<ranked>(forward_ + shared_length_, synthetic_length_,
                                                position - synthetic_begin);
    }
    // Arbitrary physical coordinates can name padding between strands.
    detail::ByteSeedSuffix textAt(std::uint64_t position) const noexcept {
        return mapText<false>(position);
    }
    // The suffix array indexes canonical starts in the sequence segments.
    detail::ByteSeedSuffix rankedTextAt(std::uint64_t position) const noexcept {
        return mapText<true>(position);
    }
    void copyPhysicalText();
    const std::uint8_t* forward_;
    std::uint64_t shared_length_;
    std::uint64_t synthetic_length_;
    std::unique_ptr<std::uint8_t[]> genome_;
    const std::uint8_t* lcp_;
    SparseUniqueness sparse_;
};

Result<std::shared_ptr<const ISeedFinder>> makeKrinonSeedFinder(
    const SearchIndexBundle&, std::shared_ptr<const SeedSearchPlan>);

} // namespace krinon::star2711b
