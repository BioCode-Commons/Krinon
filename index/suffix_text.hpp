#pragma once

#include "../reference/genome.hpp"

namespace krinon::star2711b {

// Borrowed view of one physical suffix; the reference lease owns the bases.
struct SuffixText {
    const BaseCode* bases;
    std::ptrdiff_t step;
    unsigned complement;

    unsigned operator[](std::uint64_t offset) const noexcept {
        const auto base = static_cast<unsigned>(bases[step * static_cast<std::ptrdiff_t>(offset)]);
        return base < 4 ? base ^ complement : base;
    }
};

inline SuffixText suffixText(const GenomeReferenceData& reference,
                             std::uint64_t physical) noexcept {
    const auto real = reference.storage().forward.size();
    const auto synthetic = reference.synthetic().size();
    const auto* bases = reference.starGenome().data();
    const auto sj_begin = 2 * real + 40;
    const auto reverse_sj = sj_begin + synthetic + 20;
    if (physical < real) return {bases + physical, 1, 0};
    if (physical < sj_begin) return {bases + (2 * real + 19 - physical), -1, 3};
    if (physical < reverse_sj) return {bases + real + physical - sj_begin, 1, 0};
    return {bases + real + synthetic - 1 - (physical - reverse_sj), -1, 3};
}

} // namespace krinon::star2711b
