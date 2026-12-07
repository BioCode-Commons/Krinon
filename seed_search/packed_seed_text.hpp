#pragma once

#include "../reference/view.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <memory>
#include <span>
#include <string_view>

namespace krinon::star2711b::detail {

// Continuous low-bit-first 3-bit characters. An extra zero word permits the
// two-word load at the last logical character; it never extends logical size.
struct PackedSeedView {
    const std::uint64_t* words{};
    std::uint64_t bit_offset{};
    std::uint64_t size{};
    PackedSeedView subspan(std::uint64_t offset, std::uint64_t count) const noexcept {
        return {words, bit_offset + 3 * offset, count};
    }
    std::uint64_t block(std::uint64_t offset) const noexcept {
        const auto bit = bit_offset + 3 * offset;
        const auto word = bit / 64;
        const auto shift = static_cast<unsigned>(bit % 64);
        auto value = words[word] >> shift;
        if (shift) value |= words[word + 1] << (64 - shift);
        return value;
    }
    std::uint8_t at(std::uint64_t offset) const noexcept {
        return static_cast<std::uint8_t>(block(offset) & 7);
    }
};

struct PackedSeedLayout {
    std::uint64_t length{}, words{}, bytes{};
    const char* reason{"uninspected"};
    explicit operator bool() const noexcept { return reason == nullptr; }
};

PackedSeedLayout packedSeedLayout(std::uint64_t forward_size,
    std::uint64_t synthetic_size, std::uint64_t physical_length) noexcept;

// Inspect before any physical allocation; excludes overflow and all ref codes
// not exactly representable by the equality mapping used for read queries.
PackedSeedLayout inspectPackedSeedText(std::span<const BaseCode> forward,
    std::span<const BaseCode> synthetic, std::uint64_t physical_length) noexcept;

enum class PackedPacker { Scalar, Bmi2 };
bool packedPackerHasBmi2() noexcept;
Result<PackedPacker> selectPackedPacker(std::string_view requested, bool supported);
inline const char* packedPackerName(PackedPacker packer) noexcept {
    return packer == PackedPacker::Bmi2 ? "bmi2" : "scalar";
}

class PackedSeedText {
public:
    // layout must be the successful inspection of these same immutable spans.
    PackedSeedText(std::span<const BaseCode> forward,
        std::span<const BaseCode> synthetic, PackedSeedLayout layout,
        PackedPacker packer = PackedPacker::Scalar);
    PackedSeedView view() const noexcept { return {words_.get(), 0, layout_.length}; }
    std::span<const std::uint64_t> storage() const noexcept {
        return {words_.get(), static_cast<std::size_t>(layout_.words)};
    }
private:
    PackedSeedLayout layout_;
    std::unique_ptr<std::uint64_t[]> words_;
};

// Sequential writer: each output word is written once (no per-character RMW
// of the large allocation). All upper tail bits and the guard are zeroed.
class PackedSeedWriter {
public:
    explicit PackedSeedWriter(std::uint64_t* destination) : destination_(destination) {}
    void append(std::uint8_t code) noexcept {
        pending_ |= std::uint64_t(code) << used_;
        if (used_ >= 61) {
            *destination_++ = pending_;
            pending_ = used_ == 61 ? 0 : std::uint64_t(code) >> (64 - used_);
            used_ -= 61;
        } else used_ += 3;
    }
    // Eight consecutive 3-bit codes, already packed in the low 24 bits.
    void append24(std::uint32_t block) noexcept {
        const auto bits = std::uint64_t(block & 0x00ffffffu);
        pending_ |= bits << used_;
        if (used_ >= 40) {
            *destination_++ = pending_;
            pending_ = bits >> (64 - used_); // shift 1..24; never 64
            used_ -= 40;
        } else used_ += 24;
    }
    void finish() noexcept {
        if (used_) *destination_++ = pending_;
        *destination_ = 0;
    }
private:
    std::uint64_t* destination_;
    std::uint64_t pending_{};
    unsigned used_{};
};

inline constexpr std::size_t packedSeedQueryLimit = 650;
inline constexpr std::size_t packedSeedQueryWords = 32; // ceil(650*3/64)+1
inline PackedSeedView packSeedQuery(std::span<const BaseCode> query,
    std::array<std::uint64_t, packedSeedQueryWords>& storage) noexcept {
    PackedSeedWriter writer(storage.data());
    for (const auto base : query) {
        const auto raw = static_cast<std::uint8_t>(base);
        writer.append(raw <= 5 ? raw : 6); // Spacer 11 must not alias T (3).
    }
    writer.finish();
    return {storage.data(), 0, query.size()};
}

// The immutable choice is resolved once by the factory. Each call dispatches
// a complete query/segment, never a single eight-character block.
void appendPackedSeedReference(PackedSeedWriter&, std::span<const BaseCode>,
    bool reverse, PackedPacker) noexcept;
PackedSeedView packSeedQueryBmi2(std::span<const BaseCode>,
    std::array<std::uint64_t, packedSeedQueryWords>&) noexcept;
inline PackedSeedView packSeedQueryWithPacker(std::span<const BaseCode> query,
    std::array<std::uint64_t, packedSeedQueryWords>& storage, PackedPacker packer) noexcept {
    if (packer == PackedPacker::Bmi2) return packSeedQueryBmi2(query, storage);
    return packSeedQuery(query, storage);
}

// known is a trusted, already matched prefix. Logical bounds, including the
// reference suffix end, limit every comparison; guards only make loads safe.
// A null query view selects the no-allocation path for reads longer than 650.
inline std::uint64_t packedSeedPrefix(std::span<const BaseCode> raw,
    PackedSeedView query, PackedSeedView reference, std::uint64_t position,
    std::uint64_t known) noexcept {
    const auto available = position <= reference.size ? reference.size - position : 0;
    const auto limit = std::min<std::uint64_t>(raw.size(), available);
    auto matched = std::min(known, limit);
    if (query.words) {
        const auto packed_limit = std::min(limit, query.size);
        while (matched < packed_limit) {
            const auto count = std::min<std::uint64_t>(21, packed_limit - matched);
            const auto mask = (std::uint64_t{1} << (3 * count)) - 1; // 3..63, never 64
            const auto different = (query.block(matched) ^ reference.block(position + matched)) & mask;
            if (different) return matched + std::countr_zero(different) / 3;
            matched += count;
        }
    }
    for (; matched < limit; ++matched)
        if (static_cast<std::uint8_t>(raw[matched]) != reference.at(position + matched)) break;
    return matched;
}

} // namespace krinon::star2711b::detail
