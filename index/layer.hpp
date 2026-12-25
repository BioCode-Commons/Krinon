#pragma once

#include "lanes.hpp"

namespace krinon::star2711b::layer {

inline constexpr std::string_view magic = "KRLAYER1";
inline constexpr std::string_view format = "krinon-layer";
inline constexpr unsigned all = 7;
inline constexpr unsigned group(std::uint64_t n) noexcept {
    if (n <= lanes::capacity || n > lanes::limit) return 0;
    return n < 32 ? 1 : n < 64 ? 2 : 4;
}

// Offset within the 85 sorted groups, including every terminal prefix.
// Terminal symbols all sort after T.
inline constexpr unsigned triple(unsigned a, unsigned b, unsigned c) noexcept {
    if (a >= 4) return 84;
    if (b >= 4) return 21*a + 20;
    return 21*a + 5*b + (c < 4 ? c : 4);
}

} // namespace krinon::star2711b::layer
