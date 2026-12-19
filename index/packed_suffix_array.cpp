#include "packed_suffix_array.hpp"

#include <algorithm>
#include <bit>
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif
#include <cstring>
#include <limits>
#include <stdexcept>

namespace krinon::star2711b {
namespace {

std::uint64_t readWord(const std::uint8_t* bytes) noexcept {
    if constexpr (std::endian::native == std::endian::little) {
        std::uint64_t word;
        std::memcpy(&word, bytes, sizeof(word));
        return word;
    } else {
        std::uint64_t word = 0;
        for (unsigned i = 0; i < 8; ++i) word |= std::uint64_t(bytes[i]) << (8*i);
        return word;
    }
}

void writeWord(std::uint8_t* bytes, std::uint64_t word) noexcept {
    if constexpr (std::endian::native == std::endian::little)
        std::memcpy(bytes, &word, sizeof(word));
    else
        for (unsigned i = 0; i < 8; ++i)
            bytes[i] = static_cast<std::uint8_t>(word >> (8*i));
}


} // namespace

PackedSuffixArray::PackedSuffixArray(const PackedSuffixArray& other)
    : count_(other.count_), payload_bytes_(other.payload_bytes_), width_(other.width_),
      mask_(other.mask_), bytes_(other.bytes_), mapped_owner_(other.mapped_owner_),
      data_(mapped_owner_ ? other.data_ : bytes_.data()) {}
PackedSuffixArray& PackedSuffixArray::operator=(const PackedSuffixArray& other) {
    if (this!=&other) *this=PackedSuffixArray(other);
    return *this;
}

PackedSuffixArray PackedSuffixArray::fromView(std::uint8_t width, std::size_t count,
    std::span<const std::uint8_t> bytes, std::shared_ptr<const void> owner) {
    const auto payload=requiredBytes(count,width);
    if (!owner || bytes.size()<payload+7)
        throw std::invalid_argument("mapped packed array lacks owner or guards");
    PackedSuffixArray result;
    result.count_=count; result.payload_bytes_=payload; result.width_=width;
    result.mask_=~std::uint64_t{0}>>(64-width);
    result.data_=bytes.data(); result.mapped_owner_=std::move(owner);
    return result;
}

std::uint8_t PackedSuffixArray::widthFor(std::uint64_t physical_length) {
    if (physical_length == 0)
        throw std::invalid_argument("physical sequence length must be positive");
    const auto bits = std::bit_width(physical_length-1);
    return static_cast<std::uint8_t>(bits == 0 ? 1 : bits);
}

std::size_t PackedSuffixArray::requiredBytes(std::size_t count,
                                              std::uint8_t width) {
    if (width == 0 || width > 64 ||
        count > (std::numeric_limits<std::size_t>::max()-7)/width)
        throw std::invalid_argument("invalid packed suffix array dimensions");
    return (count*width+7)/8;
}

PackedSuffixArray::PackedSuffixArray(std::size_t count,
                                     std::uint64_t physical_length)
    : count_(count), payload_bytes_(requiredBytes(count, widthFor(physical_length))),
      width_(widthFor(physical_length)),
      mask_(std::numeric_limits<std::uint64_t>::max() >> (64-width_)),
      bytes_(payload_bytes_+7, 0) {
    data_=bytes_.data();
}

PackedSuffixArray::PackedSuffixArray(std::span<const std::uint32_t> values,
                                     std::uint64_t physical_length)
    : PackedSuffixArray(values.size(), physical_length) {
    for (std::size_t i = 0; i < values.size(); ++i)
        put(i, values[i]);
}

PackedSuffixArray::PackedSuffixArray(std::span<const std::uint64_t> values,
                                     std::uint64_t physical_length)
    : PackedSuffixArray(values.size(), physical_length) {
    for (std::size_t i = 0; i < values.size(); ++i)
        put(i, values[i]);
}

PackedSuffixArray PackedSuffixArray::consume(std::vector<std::uint64_t> values,std::size_t skip,
                                             std::uint64_t physical_length,int threads) {
    if (skip>values.size()) throw std::invalid_argument("invalid suffix offset");
    const auto width=widthFor(physical_length);
    const auto count=values.size()-skip;
    const auto size=requiredBytes(count,width);
    std::vector<std::uint8_t> out;
    out.reserve(size+7);
    // Every set of 64 positions occupies exactly width whole words. Workers
    // own disjoint words, including the last partly filled word and its guard.
    constexpr auto block=packBlock;
    for (std::size_t first=0;first<count;first+=block) {
        const auto last=first+std::min(count-first,block);
        out.resize(requiredBytes(last,width)+7);
#if defined(_OPENMP)
        #pragma omp parallel for schedule(static) num_threads(threads) if(last-first>=65536)
#endif
        for (std::size_t i=first;i<last;i+=64) {
            auto* dest=out.data()+i/64*width*8;
            std::uint64_t word=0;
            unsigned used=0;
            const auto stop=std::min(i+64,last);
            for (auto j=i;j<stop;++j) {
                const auto x=values[j+skip];
                word|=x<<used;
                used+=width;
                if (used>=64) {
                    writeWord(dest,word);
                    dest+=8;
                    used-=64;
                    word=used ? x>>(width-used) : 0;
                }
            }
            if (used) writeWord(dest,word);
        }
#if defined(__linux__)
        // Only return whole pages wholly inside the consumed part of this
        // private, trivially destructible vector. Its boundary words stay live.
        const auto page=static_cast<std::uintptr_t>(::sysconf(_SC_PAGESIZE));
        const auto begin=reinterpret_cast<std::uintptr_t>(values.data()+skip+first);
        const auto end=reinterpret_cast<std::uintptr_t>(values.data()+skip+last);
        const auto lo=(begin+page-1)/page*page,hi=end/page*page;
        if (hi>lo) ::madvise(reinterpret_cast<void*>(lo),hi-lo,MADV_DONTNEED);
#endif
    }
    (void)threads;
    out.resize(size);
    return fromBytes(width,count,std::move(out));
}

void PackedSuffixArray::put(std::size_t rank, std::uint64_t value) {
    const auto bit = rank*width_;
    const auto shift = static_cast<unsigned>(bit%8);
    auto* target = bytes_.data()+bit/8;
    writeWord(target, readWord(target) | (value << shift));
    if (static_cast<unsigned>(width_)+shift > 64)
        writeWord(target+8, readWord(target+8) | (value >> (64-shift)));
}

PackedSuffixArray PackedSuffixArray::zeroed(std::size_t count, std::uint8_t width) {
    auto bytes = std::vector<std::uint8_t>(requiredBytes(count, width)+7, 0);
    bytes.resize(requiredBytes(count, width));
    return fromBytes(width, count, std::move(bytes));
}

void PackedSuffixArray::set(std::size_t rank, std::uint64_t value) {
    const auto bit = rank*width_;
    const auto shift = unsigned(bit%8);
    auto* target = bytes_.data()+bit/8;
    writeWord(target, (readWord(target) & ~(mask_ << shift)) | (value << shift));
    if (unsigned(width_)+shift > 64)
        writeWord(target+8, (readWord(target+8) & ~(mask_ >> (64-shift))) |
            (value >> (64-shift)));
}

PackedSuffixArray PackedSuffixArray::fromBytes(std::uint8_t width,
    std::size_t count, std::vector<std::uint8_t> bytes) {
    const auto payload = requiredBytes(count, width);
    if (bytes.size() != payload)
        throw std::invalid_argument("packed suffix array byte count differs");
    PackedSuffixArray result;
    result.count_ = count;
    result.width_ = width;
    result.mask_ = std::numeric_limits<std::uint64_t>::max() >> (64-width);
    result.payload_bytes_ = payload;
    result.bytes_ = std::move(bytes);
    result.bytes_.resize(payload+7, 0);
    result.data_=result.bytes_.data();
    return result;
}

} // namespace krinon::star2711b
