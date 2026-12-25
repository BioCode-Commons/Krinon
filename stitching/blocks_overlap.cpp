#include "stitch_detail.hpp"

#include <algorithm>

// Algorithm transcribed from STAR 2.7.11b/source/blocksOverlap.cpp.
// Keep branch order, score arithmetic, and candidate tie rules aligned with STAR.
namespace krinon::star2711b::stitch_detail {

// Exons are ordered along the read. Intersect their half-open read
// intervals only when both map to the same genomic diagonal.
uint blocksOverlap(const Transcript& first, const Transcript& second) {
    uint overlap = 0;
    uint i = 0, j = 0;
    while (i < first.nExons && j < second.nExons) {
        const auto& a = first.exons[i];
        const auto& b = second.exons[j];
        const auto end_a = a[EX_R] + a[EX_L];
        const auto end_b = b[EX_R] + b[EX_L];
        if (a[EX_R] >= end_b) {
            ++j;
        } else if (b[EX_R] >= end_a) {
            ++i;
        } else {
            if (a[EX_G] - a[EX_R] == b[EX_G] - b[EX_R])
                overlap += std::min(end_a, end_b) - std::max(a[EX_R], b[EX_R]);
            if (end_a <= end_b) ++i;
            if (end_b <= end_a) ++j;
        }
    }
    return overlap;
}

} // namespace krinon::star2711b::stitch_detail
