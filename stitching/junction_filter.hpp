#pragma once

#include "../reference/view.hpp"

#include <bit>
#include <cstdint>
#include <span>
#include <vector>

namespace krinon::star2711b::krinon_stitch {

// Most candidate introns are absent from the annotation. Test two bits
// in the same word before searching the sorted table. A hit always needs
// the original exact lookup. The key uses inclusive ends, like sameMate.
class JunctionFilter {
public:
    explicit JunctionFilter(std::span<const SjdbEntry> entries)
        : words_(std::bit_ceil((entries.size() + 7) / 8)) {
        for (const auto& entry : entries) {
            const auto [index, bits] = key(entry.lookup_intron.begin.value,
                                           entry.lookup_intron.end.value - 1);
            words_[index] |= bits;
        }
    }

    bool mayContain(std::uint64_t start, std::uint64_t end) const noexcept {
        const auto [index, bits] = key(start, end);
        return (words_[index] & bits) == bits;
    }

private:
    struct Key { std::size_t index; std::uint64_t bits; };
    Key key(std::uint64_t start, std::uint64_t end) const noexcept {
        const auto hash = start * 0x9e3779b97f4a7c15ULL ^ end * 0xd6e8feb86659fd93ULL;
        return {static_cast<std::size_t>(hash >> 16) & (words_.size() - 1),
                (1ULL << (hash >> 58)) | (1ULL << ((hash >> 52) & 63))};
    }

    std::vector<std::uint64_t> words_;
};

} // namespace krinon::star2711b::krinon_stitch
