#pragma once

#include "sa_delivery.hpp"
#include "../index/krinon_tail_extension.hpp"

#include "../common/owned_page_range.hpp"

namespace krinon::star2711b {
namespace detail {
struct TailKeyInterval { std::uint64_t begin,end; };
// Return the complete equality interval, or the insertion point for an absent
// key. Callers conservatively include its immediate neighbours for byte search.
template<class Key> inline TailKeyInterval tailKeyInterval(
    std::uint64_t begin,std::uint64_t end,std::uint32_t low,std::uint32_t high,Key key) {
    auto left=begin,right=end;
    std::uint32_t right_key=65536; // Sentinel for the exclusive bucket end.
    while(left<right) {
        const auto middle=left+(right-left)/2;
        const auto value=key(middle);
        if(value<low)left=middle+1;
        else {right=middle;right_key=value;}
    }
    const auto first=left;
    auto last=first;
    // right_key is the already-read key at lower_bound; do not fetch it twice.
    if(first<end && right_key<=high) {
        last=first+1;
        if(last<end && key(last)<=high) {
            left=last+1;right=end;
            while(left<right) {
                const auto middle=left+(right-left)/2;
                if(key(middle)<=high)left=middle+1;else right=middle;
            }
            last=left;
        }
    }
    return {first,last};
}
// tail contains exactly length canonical two-bit bases. A pair 11 is T;
// the low trailing 1 bits (rounded down to pairs) count the trailing T run.
inline unsigned tailPrefixCertificate(std::uint32_t tail,unsigned length) noexcept {
    return length-std::countr_one(tail)/2;
}
struct TailSearchStatistics {
    std::uint64_t calls=0,key_queries=0,key_lookups=0,legacy_fallbacks=0,
                  unique_verified=0,unique_proven=0,collision_fallbacks=0,
                  prefix_skipped_characters=0,fully_certified_queries=0,reference_verifications=0;
};
// Only a diagnostic caller installs a per-worker sink. The ordinary template
// specialization has no probe increments or statistics writes in its hot loop.
inline thread_local TailSearchStatistics* tailSearchStatistics=nullptr;
}


class KrinonTailSeedSearch final : public ISuffixSeedSearch {
public:
    KrinonTailSeedSearch(std::shared_ptr<const SuffixArrayIndex>,
        std::shared_ptr<const GenomeReferenceData>,
        std::shared_ptr<const KrinonTailExtension>, SeedConfig);
    Status search(const MappingRead&, SuffixSeedSearchResult&) const override;
private:
    friend struct KrinonTailSearchTestAccess;
    struct Match { std::uint64_t length; SuffixInterval suffixes; };
    bool store(SuffixSeedSearchResult&, Match,
                 std::uint64_t, unsigned, MateId) const;
    void preparePrefixes(Match, std::uint64_t, std::uint64_t,
                         std::span<SuffixSeedPrefix>) const;
    Match longest(std::span<const BaseCode>) const;
    template<bool Profile, bool KeyPrefix> Match longestImpl(std::span<const BaseCode>) const;
    std::shared_ptr<const SuffixArrayIndex> index_;
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const KrinonTailExtension> extension_;
    SeedConfig config_;
    bool key_prefix_;
    std::unique_ptr<std::uint8_t[]> genome_;
    const std::uint8_t* lcp_;
};

Result<std::shared_ptr<const ISeedFinder>> makeKrinonTailSeedFinder(
    const SearchIndexBundle&, std::shared_ptr<const SeedSearchPlan>);

} // namespace krinon::star2711b
