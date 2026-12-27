#pragma once

#include "../index/layer.hpp"

#include <algorithm>
#include <bit>
#include <cstring>

namespace krinon::star2711b::layer {

// A complete result reaches the query end or exhausts suffixes matching the next base. A partial
// result bounds every longer match within [first, end).
struct Range {
    unsigned first, end, matched;
    bool complete;
};

inline unsigned selectOne(std::uint64_t bits, unsigned ordinal) noexcept {
    while (ordinal--) bits &= bits - 1;
    return std::countr_zero(bits);
}

inline std::uint64_t word(const std::uint8_t* row, unsigned i) noexcept {
    std::uint64_t w;
    std::memcpy(&w, row + i*8, sizeof(w));
    return w;
}

// The query key has four digits, first digit in bits 7..6, padded with
// zero digits when length < 4. Length counts bases after the 14-base key.
inline Range bytes(const std::uint8_t* row, unsigned n, unsigned key, unsigned length) noexcept {
    const auto depth = std::min(length, 4u);
    for (unsigned d = depth; d; --d) {
        const unsigned mask = 255u & (255u << (8 - 2*d));
        unsigned first = 0;
        while (first < n && (row[first] & mask) < (key & mask)) ++first;
        unsigned end = first;
        while (end < n && (row[end] & mask) == (key & mask)) ++end;
        if (first != end) return {first, end, d, d < depth || d == length};
    }
    return {0, n, 0, true};
}

template<bool terminal>
inline Range groups(const std::uint8_t* row, unsigned n, unsigned key, unsigned length) noexcept {
    const auto a = key >> 6, b = (key >> 4) & 3, c = (key >> 2) & 3;
    const unsigned ones = terminal ? row[29] : std::popcount(word(row, 0));
    const auto boundary = [&](unsigned j) {
        unsigned i = j >= ones;
        unsigned prior = i ? ones : 0;
        if constexpr (terminal) {
            const unsigned second = row[30], third = row[31] & 127;
            i += (j >= second) + (j >= third);
            if (j >= second) prior = second;
            if (j >= third) prior = third;
        }
        return 64*i + selectOne(word(row, i), j - prior) - j;
    };
    for (unsigned d = std::min(3u, length); d; --d) {
        unsigned lo, span;
        if constexpr (terminal) {
            lo = 21*a + (d > 1 ? 5*b : 0) + (d == 3 ? c : 0);
            span = d == 3 ? 1 : d == 2 ? 5 : 21;
        } else {
            span = 1u << (6 - 2*d);
            lo = (key >> 2) & ~(span - 1);
        }
        const auto first = boundary(lo), end = boundary(lo + span);
        if (first == end) continue;
        if constexpr (!terminal) {
            if (d == 3 && length >= 4) {
                const auto low = word(row, 2) ^ ((key & 1) ? 0ULL : ~0ULL);
                const auto high = word(row, 3) ^ ((key & 2) ? 0ULL : ~0ULL);
                // Both endpoints are at most 63 for these rows.
                const auto hits = low & high & ((1ULL << end) - (1ULL << first));
                if (hits) return {unsigned(std::countr_zero(hits)), 64u - std::countl_zero(hits),
                                  4, length == 4};
                return {first, end, 3, true};
            }
        }
        return {first, end, d, d < 3 || d == length};
    }
    return {0, n, 0, true};
}

inline Range lookup(const std::uint8_t* row, unsigned n, unsigned key, unsigned length) noexcept {
    if (n >= 64 || (row[31] & 128)) return groups<true>(row, n, key, length);
    if (n < 32) return bytes(row, n, key, length);
    return groups<false>(row, n, key, length);
}

// For small exact intervals the previous suffix always attains best.
// A smaller LCP ends the run, a larger one repeats the same mismatch.
// At equality the next suffix can extend the match.
template<class Extend>
inline Range scan(unsigned width, unsigned known, unsigned length,
                  const std::uint8_t* lcp, Extend extend) noexcept {
    unsigned best = extend(0, known), first = 0, i = 1;
    for (; i < width; ++i) {
        if (lcp[i] < best) break;
        if (lcp[i] == best && best < length) {
            const auto next = extend(i, best);
            if (next > best) {
                first = i;
                best = next;
            }
        }
    }
    return {first, i, best, true};
}

} // namespace krinon::star2711b::layer
