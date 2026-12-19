#pragma once

#include <cstddef>
#include <cstdint>
#include <bit>
#include <cstring>
#include <iterator>
#include <memory>
#include <span>
#include <vector>

namespace krinon::star2711b {

// LSB-first, little-endian storage for SA positions and multilevel SAi values.
// In the suffix array, positions remain physical-sequence
// coordinates; unlike STAR's SA, their strand is already encoded by the
// physical coordinate and does not need a separate bit.
class PackedSuffixArray {
public:
    class const_iterator {
    public:
        using iterator_concept = std::forward_iterator_tag;
        using iterator_category = std::forward_iterator_tag;
        using value_type = std::uint64_t;
        using difference_type = std::ptrdiff_t;

        const_iterator() = default;
        value_type operator*() const noexcept { return (*owner_)[index_]; }
        const_iterator& operator++() noexcept { ++index_; return *this; }
        const_iterator operator++(int) noexcept {
            auto previous = *this;
            ++*this;
            return previous;
        }
        friend bool operator==(const const_iterator&, const const_iterator&) = default;

    private:
        friend class PackedSuffixArray;
        const_iterator(const PackedSuffixArray* owner, std::size_t index)
            : owner_(owner), index_(index) {}
        const PackedSuffixArray* owner_ = nullptr;
        std::size_t index_ = 0;
    };

    PackedSuffixArray() = default;
    PackedSuffixArray(const PackedSuffixArray&);
    PackedSuffixArray& operator=(const PackedSuffixArray&);
    PackedSuffixArray(PackedSuffixArray&&) noexcept = default;
    PackedSuffixArray& operator=(PackedSuffixArray&&) noexcept = default;
    PackedSuffixArray(std::span<const std::uint32_t> values,
                      std::uint64_t physical_length);
    PackedSuffixArray(std::span<const std::uint64_t> values,
                      std::uint64_t physical_length);
    static constexpr std::size_t packBlock=1u<<24;
    // Consume the sorting workspace in bounded blocks, discarding processed
    // pages. Skip the leading sentinel when the builder supplies one.
    static PackedSuffixArray consume(std::vector<std::uint64_t> values,std::size_t skip,
                                     std::uint64_t physical_length,int threads);
    static PackedSuffixArray fromBytes(std::uint8_t width, std::size_t count,
                                       std::vector<std::uint8_t> bytes);
    // Read-only owner-backed view; the caller supplies seven readable guard
    // bytes after the packed payload. Shared ownership pins the mapped file.
    static PackedSuffixArray fromView(std::uint8_t width, std::size_t count,
        std::span<const std::uint8_t> bytes, std::shared_ptr<const void> owner);
    static std::uint8_t widthFor(std::uint64_t physical_length);
    static std::size_t requiredBytes(std::size_t count, std::uint8_t width);

    // Construction-only write to owned storage with an in-range rank/value.
    // Mapped views are immutable; the multilevel prefix builder uses owned storage.
    static PackedSuffixArray zeroed(std::size_t count, std::uint8_t width);
    void set(std::size_t rank, std::uint64_t value);

    // As in STAR PackedArray.h, expose this tiny hot accessor to the compiler
    // and retain the mask with the layout. memcpy permits unaligned loads
    // without violating C++ aliasing; widths above 57 keep the second-word path.
    std::uint64_t operator[](std::size_t rank) const noexcept {
        const auto read_word = [](const std::uint8_t* bytes) {
            std::uint64_t word = 0;
            if constexpr (std::endian::native == std::endian::little)
                std::memcpy(&word, bytes, sizeof(word));
            else
                for (unsigned i = 0; i < 8; ++i)
                    word |= std::uint64_t(bytes[i]) << (8*i);
            return word;
        };
        const auto bit = rank*width_;
        const auto shift = static_cast<unsigned>(bit%8);
        const auto* source = data_+bit/8;
        auto value = read_word(source) >> shift;
        if (static_cast<unsigned>(width_)+shift > 64)
            value |= read_word(source+8) << (64-shift);
        return value & mask_;
    }
    // Width 33 is a specialized sequential decoder; Width 0 keeps all other
    // packed formats on their existing random accessor. The caller chooses
    // Width 33 only for a 33-bit array and consumes in-range ranks.
    template<unsigned Width> class Reader {
        static_assert(Width == 0 || Width == 33);
    public:
        Reader(const PackedSuffixArray& owner, std::size_t first)
            : owner_(owner), rank_(first) {
            if constexpr (Width == 33) {
                bytes_ = owner.data_ + first*33/8;
                shift_ = first%8;
            }
        }
        std::uint64_t next() noexcept {
            if constexpr (Width == 0) return owner_[rank_++];
            else {
                std::uint64_t word;
                if constexpr (std::endian::native == std::endian::little)
                    std::memcpy(&word, bytes_, 8);
                else {
                    word = 0;
                    for (unsigned i=0; i<8; ++i) word |= std::uint64_t(bytes_[i]) << (8*i);
                }
                const auto result = (word >> shift_) & 0x1ffffffffULL;
                ++shift_;
                bytes_ += 4 + (shift_ >> 3);
                shift_ &= 7;
                return result;
            }
        }
    private:
        const PackedSuffixArray& owner_;
        std::size_t rank_;
        const std::uint8_t* bytes_ = nullptr;
        unsigned shift_ = 0;
    };
    template<unsigned Width> Reader<Width> reader(std::size_t first) const {
        return Reader<Width>(*this, first);
    }
    void prefetchRank(std::size_t rank) const noexcept {
#if defined(__GNUC__) || defined(__clang__)
        __builtin_prefetch(data_ + rank*width_/8, 0, 1);
#endif
    }
    std::size_t size() const noexcept { return count_; }
    bool empty() const noexcept { return count_ == 0; }
    std::uint8_t bitWidth() const noexcept { return width_; }
    std::size_t storageBytes() const noexcept { return data_ ? payload_bytes_+7 : 0; }
    std::span<const std::uint8_t> packedBytes() const noexcept {
        return {data_, payload_bytes_};
    }
    const_iterator begin() const noexcept { return {this, 0}; }
    const_iterator end() const noexcept { return {this, count_}; }

private:
    PackedSuffixArray(std::size_t count, std::uint64_t physical_length);
    void put(std::size_t rank, std::uint64_t value);
    std::size_t count_ = 0;
    std::size_t payload_bytes_ = 0;
    std::uint8_t width_ = 1;
    std::uint64_t mask_ = 1;
    // Seven zero bytes make unaligned 64-bit reads safe for the final entry.
    std::vector<std::uint8_t> bytes_;
    std::shared_ptr<const void> mapped_owner_;
    const std::uint8_t* data_ = nullptr;
};

} // namespace krinon::star2711b
