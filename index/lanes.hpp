#pragma once

#include <cstdint>
#include <string_view>

namespace krinon::star2711b::lanes {

// Each 32-byte row holds 16 little-endian keys or one tree block. Store all keys through size 16
// and sample evenly for sizes 17..128. Larger buckets use a tree when available and full binary
// search otherwise.
inline constexpr std::string_view magic = "KRHALFL1";
inline constexpr unsigned k = 14, tail = 8, samples = 16;
inline constexpr unsigned capacity = samples, limit = 128;
inline constexpr unsigned rowBytes = capacity * 2;
inline constexpr unsigned padding(std::uint64_t original_rows) noexcept {
    return (64 - (original_rows & 63)) & 63;
}
inline constexpr unsigned offset(unsigned lane, unsigned count) noexcept {
    return lane * count / capacity;
}

// Both the builder and a layer lookup that needs the old sample order
// read from the suffix start. A terminal symbol sorts after every
// canonical completion, so fill the remaining digits with T.
template<class Suffix>
inline std::uint16_t sampleKey(Suffix suffix) noexcept {
    unsigned value = 0;
    for (unsigned i = 0; i < tail; ++i) {
        const auto base = suffix[k + i];
        if (base >= 4) {
            const auto remaining = 2 * (tail - i);
            return (value << remaining) | ((1u << remaining) - 1);
        }
        value = (value << 2) | base;
    }
    return value;
}

} // namespace krinon::star2711b::lanes
