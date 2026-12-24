#pragma once

#include "../../seed_search/sa_delivery.hpp"
#include <algorithm>
#include <array>

namespace krinon::star2711b::test {

inline bool sameSeed(const SuffixSeedPiece& a, const SuffixSeedPiece& b,
                     const SuffixArrayIndex& index, const GenomeReferenceData& reference) {
    if (a.read_start != b.read_start || a.length != b.length ||
        a.multiplicity != b.multiplicity || a.fragment != b.fragment) return false;
    if (a.direction == b.direction && a.sa_begin == b.sa_begin && a.sa_end == b.sa_end &&
        a.sa_shift == b.sa_shift) return true;
    const auto real = reference.storage().forward.size();
    const auto synthetic = reference.synthetic().size();
    const auto forward_sj = 2 * real + 40;
    const auto reverse_sj = forward_sj + synthetic + 20;
    std::vector<std::array<std::uint64_t, 2>> hits[2];
    const SuffixSeedPiece* pieces[]{&a, &b};
    for (unsigned side = 0; side < 2; ++side) {
        const auto& piece = *pieces[side];
        for (auto rank = piece.sa_begin; rank <= piece.sa_end; ++rank) {
            auto position = index.suffixArray()[rank] + piece.sa_shift;
            std::uint64_t strand = 0;
            if (position < real) {
            } else if (position < forward_sj) {
                position = 2 * real + 20 - position - piece.length;
                strand = 1;
            } else if (position < reverse_sj) position = real + position - forward_sj;
            else {
                position = real + synthetic - (position - reverse_sj) - piece.length;
                strand = 1;
            }
            hits[side].push_back({position, strand ^ piece.direction});
        }
        std::sort(hits[side].begin(), hits[side].end());
    }
    return hits[0] == hits[1];
}

inline bool sameSeeds(const SuffixSeedSearchResult& a, const SuffixSeedSearchResult& b,
                      const SuffixArrayIndex& index, const GenomeReferenceData& reference) {
    if (a.pieces.size() != b.pieces.size()) return false;
    for (std::size_t i = 0; i < a.pieces.size(); ++i)
        if (!sameSeed(a.pieces[i], b.pieces[i], index, reference)) return false;
    return true;
}

} // namespace krinon::star2711b::test
