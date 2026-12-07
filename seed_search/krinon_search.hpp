#pragma once

#include "sa_delivery.hpp"
#include "../index/krinon_extension.hpp"

#include "../common/owned_page_range.hpp"

namespace krinon::star2711b {

struct FullUniqueProbe;
struct InterleavedFrame;
class InterleavedSearchTask;
class InterleavedLookup;
struct AnchorUniqueProbe;
struct SplicePairProbe;
class KrinonSeedSearch final : public ISuffixSeedSearch {
public:
    KrinonSeedSearch(std::shared_ptr<const SuffixArrayIndex>,
        std::shared_ptr<const GenomeReferenceData>,
        std::shared_ptr<const KrinonSearchExtension>, SeedConfig);
    Status search(const MappingRead&, SuffixSeedSearchResult&) const override;
    Status searchFullUnique(const MappingRead&, SuffixSeedSearchResult&, FullUniqueProbe&) const;
    Status searchAnchorUnique(const MappingRead&, SuffixSeedSearchResult&, AnchorUniqueProbe&) const;
    Status searchAnchorPair(const MappingRead&, SuffixSeedSearchResult&, AnchorUniqueProbe&) const;
    Status searchSplicePair(const MappingRead&, SuffixSeedSearchResult&, SplicePairProbe&) const;
    const SeedConfig& config() const noexcept { return config_; }
public:
    // Narrow native asynchronous capability; scalar interfaces stay unchanged.
    InterleavedSearchTask searchInterleaved(InterleavedFrame&, const MappingRead&, SuffixSeedSearchResult&, AnchorUniqueProbe&) const;
private:
    friend class InterleavedLookup;
    struct Match { std::uint64_t length; SuffixInterval suffixes; };
    bool store(SuffixSeedSearchResult&, Match,
                 std::uint64_t, unsigned, MateId) const;
    void preparePrefixes(Match, std::uint64_t, std::uint64_t,
                         std::span<SuffixSeedPrefix>) const;
    Match longest(std::span<const BaseCode>) const;
    std::shared_ptr<const SuffixArrayIndex> index_;
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const KrinonSearchExtension> extension_;
    SeedConfig config_;
    std::unique_ptr<std::uint8_t[]> genome_;
    const std::uint8_t* lcp_;
};

Result<std::shared_ptr<const ISeedFinder>> makeKrinonSeedFinder(
    const SearchIndexBundle&, std::shared_ptr<const SeedSearchPlan>);

} // namespace krinon::star2711b
