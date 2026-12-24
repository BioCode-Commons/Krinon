#pragma once

#include "../index/lanes.hpp"

#include <bit>
#include <cstdint>
#include <cstring>

namespace krinon::star2711b::lanes {

inline std::uint16_t keyAt(const std::uint8_t* row, unsigned pos) noexcept {
    const auto* p = row + 2 * pos;
    if constexpr (std::endian::native == std::endian::little) {
        std::uint16_t value;
        std::memcpy(&value, p, sizeof(value));
        return value;
    }
    return p[0] | (unsigned(p[1]) << 8);
}

struct Bounds { unsigned first, end; };

// Keys are sorted only in the valid lanes. Full-width masks must include
// lane 15. Short queries cover every completion between low and high.
inline Bounds bounds(const std::uint8_t* row, unsigned n, unsigned low, unsigned high) noexcept {
    unsigned first = 0, end = 0;
    for (unsigned i = 0; i < n; ++i) {
        const auto key = keyAt(row, i);
        first += key < low;
        end += key <= high;
    }
    return {first, end};
}

inline unsigned prefixLength(unsigned query, unsigned key) noexcept {
    return k + std::countl_zero(std::uint16_t(query ^ key)) / 2;
}

// A short query denotes the full interval of its eight-base completions.
inline Bounds completions(unsigned code, unsigned length) noexcept {
    const auto shift = 2 * (tail - length);
    const auto low = code << shift;
    return {low, low + (1u << shift)};
}

// Include both neighbors. A predecessor or successor outside a set of
// identical sample keys can be the only witness of the longest match.
inline Bounds bracket(Bounds hits, unsigned count) noexcept {
    const unsigned left = hits.first ? hits.first - 1 : 0;
    if (count > capacity)
        return {offset(left, count), hits.end < capacity ? offset(hits.end, count) + 1 : count};
    return {left, hits.end + (hits.end < count)};
}

// A separator is encoded as T followed entirely by T. A successor that
// overstates a partial match must have both a padded T and a later mismatch.
inline bool paddedSuccessor(unsigned key) noexcept { return (key & 15) == 15; }
inline bool exactPrefix(unsigned code) noexcept { return (code & 3) != 3; }

} // namespace krinon::star2711b::lanes
