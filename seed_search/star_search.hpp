#pragma once

#include <cstdint>
#include <memory>
#include <vector>
#include "sa_delivery.hpp"
#include "../reference/genome.hpp"
#include "../index/suffix_array_index.hpp"

namespace krinon::star2711b {

inline constexpr std::string_view star_seed_search_domain =
    "star-2.7.11b-full-sa-sparse1-v1";

using StarSeedPiece = SuffixSeedPiece;
using StarSeedCounters = SuffixSeedCounters;
using StarSeedSearchResult = SuffixSeedSearchResult;

// Immutable and safe to share between workers. Only the default STAR
// genomeSAsparseD=1 search domain is currently supported by this index.
class StarSeedSearch : public ISuffixSeedSearch {
public:
    StarSeedSearch(std::shared_ptr<const SuffixArrayIndex> index,
                   std::shared_ptr<const GenomeReferenceData> reference,
                   SeedConfig policy);
    Result<StarSeedSearchResult> search(const MappingRead& read) const;
    // Reuse PC/split storage, as STAR does in its per-worker ReadAlign.
    Status search(const MappingRead& read, StarSeedSearchResult& out) const override;
    const SuffixArrayIndex& index() const noexcept { return *index_; }
    const GenomeReferenceData& reference() const noexcept { return *reference_; }
private:
    struct Match {
        std::uint64_t length, begin, end, multiplicity;
    };
    Match longest(const MappingRead& read, std::uint64_t start,
                  std::uint64_t length, bool forward) const;
    template<bool WordComparison>
    std::uint64_t compare(const MappingRead& read, std::uint64_t start,
        std::uint64_t length, std::uint64_t known, std::uint64_t rank,
        bool forward, bool& query_greater) const;
    std::shared_ptr<const SuffixArrayIndex> index_;
    std::shared_ptr<const GenomeReferenceData> reference_;
    SeedConfig policy_;
    std::span<const BaseCode> genome_;
    std::uint64_t real_length_ = 0;

};

class StarSeedAlgorithmFactory final : public ISeedAlgorithmFactory {
public:
    std::string_view algorithmId() const noexcept override { return "star-2.7.11b-seed-v1"; }
    Result<std::shared_ptr<const ISeedFinder>> bind(
        SearchIndexLease, ReferenceLease,
        std::shared_ptr<const SeedSearchPlan>) const override;
};

} // namespace krinon::star2711b
