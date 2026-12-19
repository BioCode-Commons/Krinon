#pragma once

#include "view.hpp"

namespace krinon::star2711b {

std::vector<BaseCode> makeSyntheticJunctionSequence(
    std::span<const SjdbEntry> junctions, std::span<const BaseCode> forward,
    std::uint64_t overhang, std::span<const Chromosome> chromosomes);

} // namespace krinon::star2711b
