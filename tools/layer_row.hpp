#pragma once

#include "../index/layer.hpp"

#include <bit>
#include <cstring>
#include <stdexcept>

namespace krinon::star2711b::layer {

// tail(i) starts immediately after the 14 canonical bases. The physical
// sequence has at least four separator bytes even after the last suffix.
template<class Tail>
void encode(std::uint8_t* row, unsigned n, Tail tail) {
    std::uint8_t keys[lanes::limit];
    bool terminal = n >= 64;
    for (unsigned i = 0; i < n; ++i) {
        const auto* p = tail(i);
        if (!terminal && (p[0] | p[1] | p[2] | p[3]) >= 4) {
            // Convert the preceding complete keys without rereading the SA.
            for (unsigned j = 0; j < i; ++j) {
                const auto k = keys[j];
                keys[j] = triple(k >> 6, (k >> 4) & 3, (k >> 2) & 3);
            }
            terminal = true;
        }
        keys[i] = terminal ? triple(p[0], p[1], p[2]) :
            (p[0] << 6) | (p[1] << 4) | (p[2] << 2) | p[3];
        if (i && keys[i] < keys[i-1]) throw std::runtime_error("unsorted layer keys");
    }
    if (!terminal && n < 32) {
        std::memcpy(row, keys, n);
        std::memset(row + n, 0, lanes::rowBytes - n);
        return;
    }
    // Each group ends with a one. Its bit index is the number of suffixes
    // seen so far plus the delimiter number, including the initial one.
    std::uint64_t words[4]{1};
    unsigned seen = 0;
    for (unsigned g = 0; g < (terminal ? 85u : 64u); ++g) {
        while (seen < n && (terminal ? keys[seen] : keys[seen] >> 2) == int(g)) ++seen;
        const unsigned bit = seen + g + 1;
        words[bit / 64] |= 1ULL << (bit % 64);
    }
    if (terminal) {
        unsigned sum = 0;
        for (unsigned j = 0; j < 3; ++j) {
            sum += std::popcount(words[j]);
            words[3] |= std::uint64_t(sum) << (40 + 8*j);
        }
        words[3] |= 1ULL << 63;
    } else {
        for (unsigned i = 0; i < n; ++i) {
            words[2] |= std::uint64_t(keys[i] & 1) << i;
            words[3] |= std::uint64_t((keys[i] >> 1) & 1) << i;
        }
    }
    std::memcpy(row, words, sizeof(words));
}

} // namespace krinon::star2711b::layer
