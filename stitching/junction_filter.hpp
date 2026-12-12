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
        : words_(std::bit_ceil((entries.size() + 7) / 8)), starts_(words_.size()) {
        for (const auto& entry : entries) {
            const auto [index, bits] = key(entry.lookup_intron.begin.value,
                                           entry.lookup_intron.end.value - 1);
            words_[index] |= bits;
            const auto group = entry.lookup_intron.begin.value >> 8;
            starts_[(group >> 6) & (starts_.size() - 1)] |= 1ULL << (group & 63);
        }
    }

    bool mayContain(std::uint64_t start, std::uint64_t end) const noexcept {
        const auto [index, bits] = key(start, end);
        return (words_[index] & bits) == bits;
    }

    // A read of at most 256 bases spans at most two 256-base groups.
    // Multiple groups may share a bit, so only a negative test is final.
    bool possibleStart(std::uint64_t read, std::uint64_t genome, std::uint64_t length) const noexcept {
        if (genome < read || length > 256) return true;
        const auto first = genome - read;
        const auto occupied = [&](std::uint64_t group) {
            return (starts_[(group >> 6) & (starts_.size() - 1)] >> (group & 63)) & 1;
        };
        return occupied(first >> 8) | occupied((first + length) >> 8);
    }

private:
    struct Key { std::size_t index; std::uint64_t bits; };
    Key key(std::uint64_t start, std::uint64_t end) const noexcept {
        const auto hash = start * 0x9e3779b97f4a7c15ULL ^ end * 0xd6e8feb86659fd93ULL;
        return {static_cast<std::size_t>(hash >> 16) & (words_.size() - 1),
                (1ULL << (hash >> 58)) | (1ULL << ((hash >> 52) & 63))};
    }

    std::vector<std::uint64_t> words_, starts_;
};

} // namespace krinon::star2711b::krinon_stitch
