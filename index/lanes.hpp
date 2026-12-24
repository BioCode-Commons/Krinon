#pragma once

#include <cstdint>
#include <string_view>

namespace krinon::star2711b::lanes {

// Each 32-byte row holds 16 little-endian keys or one tree block.
// Store all keys up to 16 and sample evenly for counts 17..128.
// Large buckets without tree storage use full binary search.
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

} // namespace krinon::star2711b::lanes
