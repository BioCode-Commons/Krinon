#pragma once
#include "sa_delivery.hpp"
#include "../index/krinon_extension.hpp"
namespace krinon::star2711b {
struct FmdSaResult { std::uint64_t length=0; SuffixInterval suffixes; };
struct FmdSaStatistics {
    std::uint64_t calls=0,probes=0,characters=0,cache_hits=0,boundary_steps=0,
                  endpoint_full=0,endpoint_outside=0;
    // Last invocation only; proves that probes count distinct ranks.
    std::uint64_t visited=0;
};
// D must be the complete interval of the canonical query prefix of length h.
// Returned longest and requested prefixes >=h are complete in the global SA.
// Entries requested<h are deliberately untouched. The caller owns any earlier
// FMD captures/lazy sentinels. This terminal solver never produces an RC rank.
FmdSaResult solveFmdSa(const PackedSuffixArray&,std::span<const std::uint8_t> genome,
    std::span<const BaseCode> query,SuffixInterval domain,std::uint64_t h,
    std::span<SuffixSeedPrefix> prefixes={},std::uint64_t stride=0,
    FmdSaStatistics* statistics=nullptr);
} // namespace krinon::star2711b
