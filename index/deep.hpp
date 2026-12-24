#pragma once

#include "lanes.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <string_view>

namespace krinon::star2711b::deep {

inline constexpr std::string_view magic = "KRHALFD1";
inline constexpr unsigned limit = 1u << 19;
inline constexpr unsigned small = 128;
inline constexpr unsigned width = 5;
inline constexpr unsigned saturated = 510, terminal = 511;
inline constexpr std::uint64_t budget = (4400ULL << 20);

// Every stored offset counts two-byte words from the extra table's start.
// The first block occupies the old sample row. Child blocks of one parent
// are consecutive, in order of exit from the preorder tree.
struct Block {
    std::uint32_t splits[width];  // bit number, left ranks, left internal nodes
    std::uint32_t base, children;
    std::uint16_t mask;
    std::uint8_t size, tag;
};
static_assert(sizeof(Block) == lanes::rowBytes);
inline constexpr unsigned tag = 0xd1;
inline constexpr unsigned blockWords = sizeof(Block) / 2;
inline constexpr unsigned extraBlocks(unsigned n) { return n / 128; }
inline constexpr unsigned words(unsigned n) { return n + blockWords * extraBlocks(n); }

template<class T> inline T get(const std::uint8_t* p) noexcept {
    T value;
    std::memcpy(&value, p, sizeof(T));
    return value;
}

struct Probe {
    unsigned offset, count, last;
    bool verify;
};

// Bounds are relative to the original bucket, even after changing blocks.
// A query ending before a branch may select any leaf of the current subtree.
template<class Query>
inline Probe descend(const std::uint8_t* row, std::span<const std::uint8_t> table,
                     const Query& query, unsigned total) noexcept {
    const auto fallback = Probe{0, total, 0, false};
    const auto slots = table.size() / 2;
    const unsigned stop = 2 * query.size();
    const std::uint64_t base = get<std::uint32_t>(row + offsetof(Block, base));
    const auto endSlot = base + words(total);
    if (endSlot > slots) return fallback;
    unsigned first = 0, n = total, last = 2 * lanes::k - 1;
    for (;;) {
        unsigned i = 0, exit = 0, end = row[offsetof(Block, size)];
        if (row[offsetof(Block, tag)] != tag || end > width) return fallback;
        while (i < end) {
            const auto split = get<std::uint32_t>(row + 4 * i);
            const unsigned bit = split & 511;
            const unsigned left = (split >> 9) & (limit - 1);
            const unsigned next = i + 1 + (split >> 28);
            if (!left || left >= n || next > end || bit <= last || bit >= saturated)
                return fallback;
            if (bit >= stop) return {first, n, last / 2, true};
            last = bit;
            if (unsigned(query[bit / 2]) & (2u >> (bit & 1))) {
                exit += next - i;
                i = next;
                first += left;
                n -= left;
            } else {
                end = next;
                ++i;
                n = left;
            }
        }
        if (n == 1) return {first, 1, last / 2, true};
        if (n <= small) break;
        const auto mask = get<std::uint16_t>(row + offsetof(Block, mask));
        const unsigned flag = 1u << exit;
        if (!(mask & flag)) return {first, n, 0, false};
        const std::uint64_t start = get<std::uint32_t>(row + offsetof(Block, children));
        const auto child = start + blockWords * std::popcount(mask & (flag - 1));
        if (!row[offsetof(Block, size)] || child < base + total || child + blockWords > endSlot)
            return fallback;
        row = table.data() + child * 2;
    }
    auto* node = table.data() + 2 * (base + first);
    while (n > 1) {
        const unsigned split = get<std::uint16_t>(node);
        const unsigned bit = split & 511;
        const unsigned left = split >> 9;
        if (bit == terminal) return {first, n, 0, false};
        if (bit == saturated) return {first, n, last / 2, true};
        if (bit <= last || !left || left >= n) return fallback;
        if (bit >= stop) return {first, n, last / 2, true};
        last = bit;
        const bool right = unsigned(query[bit / 2]) & (2u >> (bit & 1));
        node += 2 * (right ? left : 1);
        first += right ? left : 0;
        n = right ? n - left : left;
    }
    return {first, 1, last / 2, true};
}

} // namespace krinon::star2711b::deep
