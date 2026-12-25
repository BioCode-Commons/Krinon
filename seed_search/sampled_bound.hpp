#pragma once

#include "../index/krinon_extension.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>

namespace krinon::star2711b::lanes {

// The 16 ranks sampled by the hybrid index depend only on the bucket size.
// Precompute membership instead of rereading sample texts or dividing per hit.
inline constexpr auto sampledRanks = [] {
    std::array<std::array<std::uint64_t, (limit + 63) / 64>, limit + 1> bits{};
    for (unsigned n = capacity + 1; n <= limit; ++n)
        for (unsigned i = 0; i < capacity; ++i) {
            const auto r = offset(i, n);
            bits[n][r / 64] |= std::uint64_t{1} << (r % 64);
        }
    return bits;
}();

// Reproduce probeRow's optional write for a *complete* result in a sampled
// bucket (17..128). A final non-T proves a matching sample is not padded.
// A singleton of an already proven shorter prefix needs no LCP reads.
// Otherwise the two neighbors decide uniqueness at the old sample depth.
inline void restoreSampleBound(std::span<const BaseCode> query, KrinonKmerEntry bucket,
                               std::uint64_t matched, SuffixInterval result,
                               bool singletonPrefix, const std::uint8_t* lcp,
                               std::uint64_t& bound) noexcept {
    const auto through = std::min<std::size_t>(query.size(), k + tail);
    if (matched < through || result.end != result.begin + 1 ||
        query[through - 1] == BaseCode::T) return;
    const auto relative = result.begin - bucket.begin;
    if (!((sampledRanks[bucket.count][relative / 64] >> (relative % 64)) & 1)) return;
    if (singletonPrefix || (lcp[result.begin] < through && lcp[result.end] < through))
        bound = through - 1;
}

} // namespace krinon::star2711b::lanes
