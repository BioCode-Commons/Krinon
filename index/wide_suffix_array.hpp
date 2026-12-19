#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace krinon::star2711b::detail {

// Internal construction helpers. Search/index interfaces and persisted v3
// packing are independent of this temporary, full-width sorting workspace.
int suffixConstructionThreads(std::size_t length, int runThreadN = 0);
std::vector<std::uint64_t> buildSuffixArraySais64(
    std::span<const std::uint8_t> symbols, int runThreadN = 0);
// Temporary high bits encode distance to padding; the input is restored
// before returning so prefix construction sees the original symbols.
void normalizeCompactRanks(std::span<std::uint64_t> suffixes,
    std::span<std::uint8_t> sequence, std::uint64_t real_length,
    std::uint64_t synthetic_length, std::uint32_t suffix_length_max, int runThreadN);
void normalizeStarSuffixRanks64(std::span<std::uint64_t> suffixes,
    std::span<const std::uint8_t> sequence, std::uint64_t real_length,
    std::uint64_t synthetic_length, std::uint32_t suffix_length_max, int runThreadN = 0);

} // namespace krinon::star2711b::detail
