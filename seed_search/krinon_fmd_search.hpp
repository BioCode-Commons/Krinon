#pragma once
#include "sa_delivery.hpp"
#include "krinon_fmd_hybrid.hpp"
#include "krinon_fmd_jump.hpp"
#include "krinon_fmd_forward.hpp"
#include "../index/krinon_fmd_jump_keys.hpp"
#include "../index/krinon_fmd_extension.hpp"
#include "../common/owned_page_range.hpp"
namespace krinon::star2711b {
namespace detail {
struct FmdSearchStatistics {
    std::uint64_t calls=0,rank_pairs=0,same_block=0,singletons=0,byte_characters=0,short_prefix_queries=0,lcp_checks=0;
    std::array<std::uint64_t,8> singleton_lengths{};
    FmdSaStatistics sa;
    FmdJumpStatistics jump;
    FmdForwardStatistics forward;
    std::array<std::uint64_t,3> handoffs{};
};
inline thread_local FmdSearchStatistics* fmdSearchStatistics=nullptr;
}
class KrinonFmdSeedSearch final : public ISuffixSeedSearch {
public:
    KrinonFmdSeedSearch(std::shared_ptr<const SuffixArrayIndex>,std::shared_ptr<const GenomeReferenceData>,
        std::shared_ptr<const KrinonFmdExtension>,SeedConfig,std::shared_ptr<const KrinonFmdJumpKeys> keys={});
    Status search(const MappingRead&,SuffixSeedSearchResult&) const override;
private:
    friend struct KrinonFmdSearchTestAccess;
    struct Match {std::uint64_t length=0;SuffixInterval suffixes;};
    bool store(SuffixSeedSearchResult&,Match,std::uint64_t,unsigned,MateId) const;
    void preparePrefixes(std::span<const BaseCode>,std::uint64_t,std::span<SuffixSeedPrefix>) const;
    Match longest(std::span<const BaseCode>,std::span<SuffixSeedPrefix> prefixes={},std::uint64_t stride=0) const;
    template<bool Profile> Match longestPortable(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    template<bool Profile> Match longestPopcnt(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    template<bool Profile,bool Shadow> Match longestHybridPortable(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    template<bool Profile,bool Shadow> Match longestHybridPopcnt(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    template<bool Profile> Match longestJumpPortable(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    template<bool Profile> Match longestJumpPopcnt(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    template<bool Profile> Match longestForwardPortable(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    template<bool Profile> Match longestForwardPopcnt(std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t) const;
    std::shared_ptr<const KrinonFmdJumpKeys> jump_keys_;
    std::shared_ptr<const SuffixArrayIndex> index_;
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const KrinonFmdExtension> extension_;
    SeedConfig config_;
    unsigned mode_;
    bool popcnt_,hybrid_,jump_,forward_;
    std::unique_ptr<std::uint8_t[]> genome_;
};
Result<std::shared_ptr<const ISeedFinder>> makeKrinonFmdSeedFinder(const SearchIndexBundle&,std::shared_ptr<const SeedSearchPlan>);
} // namespace krinon::star2711b
