#pragma once

#include <cstddef>
#include <cstdint>

namespace krinon::star2711b::detail {

// For a canonical suffix, the pointed-to byte is its first symbol. In
// reverse mode successive symbols move toward smaller addresses. Expose
// that direction to prefetches as well as to the comparison itself.
struct ByteSeedSuffix {
    const std::uint8_t* first{};
    bool reverse{};
    bool shared{};

    const std::uint8_t* address(std::uint64_t offset) const noexcept {
        const auto distance = static_cast<std::ptrdiff_t>(offset);
        return first + (reverse ? -distance : distance);
    }
    std::uint8_t operator[](std::uint64_t offset) const noexcept {
        const auto code = *address(offset);
        return code ^ (3u * (unsigned(reverse) & unsigned(code < 4)));
    }
    std::uint8_t operator*() const noexcept { return (*this)[0]; }
};

// Physical layout of each segment: F, pad[20], revcomp(F), pad[20].
// Only canonical starts occur in the suffix array. Map either gap to a
// guard byte as well so individual physical bytes can be read directly.
template<bool ranked = false>
inline ByteSeedSuffix sharedSeedSuffix(const std::uint8_t* bases, std::uint64_t size,
                                       std::uint64_t position) noexcept {
    const bool reverse = position >= size;
    const auto offset = reverse ? 2 * size + 19 - position : position;
    if constexpr (!ranked) {
        // First gap gives an offset >= size, second gap wraps past it.
        // Both segments have padding immediately before their first byte.
        if (offset >= size) return {bases - 1, false, true};
    }
    return {bases + offset, reverse, true};
}

} // namespace krinon::star2711b::detail
