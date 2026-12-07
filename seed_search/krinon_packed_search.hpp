#pragma once

#include "sa_delivery.hpp"
#include "../index/krinon_extension.hpp"

#include "packed_seed_text.hpp"

namespace krinon::star2711b {

class KrinonPackedSeedSearch final : public ISuffixSeedSearch {
public:
    KrinonPackedSeedSearch(std::shared_ptr<const SuffixArrayIndex>,
        std::shared_ptr<const GenomeReferenceData>,
        std::shared_ptr<const KrinonSearchExtension>, SeedConfig, detail::PackedSeedLayout,
        detail::PackedPacker = detail::PackedPacker::Scalar);
    Status search(const MappingRead&, SuffixSeedSearchResult&) const override;
private:
    struct Match { std::uint64_t length; SuffixInterval suffixes; };
    bool store(SuffixSeedSearchResult&, Match,
                 std::uint64_t, unsigned, MateId) const;
    void preparePrefixes(Match, std::uint64_t, std::uint64_t,
                         std::span<SuffixSeedPrefix>) const;
    Match longest(std::span<const BaseCode>, detail::PackedSeedView) const;
    std::shared_ptr<const SuffixArrayIndex> index_;
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const KrinonSearchExtension> extension_;
    SeedConfig config_;
    const detail::PackedPacker packer_;
    detail::PackedSeedText genome_;
    const std::uint8_t* lcp_;
};

} // namespace krinon::star2711b
