#pragma once

#include "extension.hpp"
#include "lanes.hpp"
#include "layer.hpp"
#include "deep.hpp"
#include "suffix_array_index.hpp"
#include "../reference/genome.hpp"

namespace krinon::star2711b {

inline constexpr std::string_view krinon_search_extension_id = "krinon-search-v1";
inline constexpr std::string_view krinon_search_extension_file = "krinon-search.ext";

struct KrinonExtensionConfig {
    unsigned kmer_bases = 14;
    unsigned samples_per_bucket = 16;
};

struct SuffixInterval {
    std::uint64_t begin = 0, end = 0;
};

struct KrinonKmerEntry {
    std::uint64_t begin, count;
    unsigned prefix;
};

// Pack the bucket length, start and count into one word when they fit. Larger layouts use
// consecutive words to preserve every bit.
class KrinonKmerDirectory {
public:
    static KrinonKmerDirectory pack(const PackedSuffixArray& starts,
        const PackedSuffixArray& counts, const PackedSuffixArray& lengths);
    static KrinonKmerDirectory fromWords(unsigned rank_bits, unsigned count_bits,
        PackedSuffixArray words);
    static KrinonKmerDirectory zeroed(std::size_t count, unsigned rank_bits, unsigned count_bits);
    KrinonKmerEntry operator[](std::uint64_t code) const noexcept {
        const auto position = code * stride_;
        const auto low = word(position);
        if (stride_ == 1)
            return {(low >> 4) & rank_mask_, (low >> count_offset_) & count_mask_, unsigned(low & 15)};
        const auto field = [&](unsigned offset, unsigned width, std::uint64_t mask) {
            const auto shift = offset % 64;
            auto value = word(position + offset / 64) >> shift;
            if (width + shift > 64) value |= word(position + offset / 64 + 1) << (64 - shift);
            return value & mask;
        };
        return {field(4, rank_bits_, rank_mask_), field(count_offset_, count_bits_, count_mask_), unsigned(low & 15)};
    }
    void set(std::uint64_t code, KrinonKmerEntry entry);
    unsigned rankBits() const noexcept { return rank_bits_; }
    unsigned countBits() const noexcept { return count_bits_; }
    unsigned wordsPerEntry() const noexcept { return stride_; }
    const PackedSuffixArray& words() const noexcept { return words_; }
private:
    std::uint64_t word(std::uint64_t position) const noexcept {
        const auto* bytes = words_.packedBytes().data() + position * 8;
        std::uint64_t value;
        if constexpr (std::endian::native == std::endian::little)
            std::memcpy(&value, bytes, sizeof(value));
        else {
            value = 0;
            for (unsigned i = 0; i < 8; ++i) value |= std::uint64_t(bytes[i]) << (8*i);
        }
        return value;
    }
    PackedSuffixArray words_;
    unsigned rank_bits_ = 1, count_bits_ = 1, count_offset_ = 5, stride_ = 1;
    std::uint64_t rank_mask_ = 1, count_mask_ = 1;
};

// Retain the most significant bases of each little-endian v3 sample.
// Equal short keys stay in the bracket until the suffix text breaks ties.
#ifdef KRINON_SMALL_SAMPLES
using KrinonSampleKey = std::uint8_t;
#else
using KrinonSampleKey = std::uint16_t;
#endif
struct alignas(16 * sizeof(KrinonSampleKey)) KrinonShortSamples {
    static constexpr unsigned bits = 8 * sizeof(KrinonSampleKey);
    static constexpr unsigned bases = bits / 2;
    KrinonSampleKey keys[16];
};

// A compact view returns its retained prefix in the high bits. Consumers
// probing full keys must use the dense loader.
struct KrinonSampleBucket {
    const std::uint8_t* data;
    bool short_key = false;
    std::uint32_t operator[](unsigned number) const noexcept {
        if (short_key) {
            const auto* keys = reinterpret_cast<const KrinonSampleKey*>(data);
            return std::uint32_t(keys[number]) << (32 - KrinonShortSamples::bits);
        }
        const auto* bytes = data + number * 4;
        std::uint32_t value;
        if constexpr (std::endian::native == std::endian::little)
            std::memcpy(&value, bytes, sizeof(value));
        else value = std::uint32_t(bytes[0]) | (std::uint32_t(bytes[1]) << 8) |
            (std::uint32_t(bytes[2]) << 16) | (std::uint32_t(bytes[3]) << 24);
        return value;
    }
};

class KrinonSearchExtension final : public IIndexExtension {
public:
    const IndexExtensionIdentity& identity() const noexcept override { return identity_; }
    const KrinonExtensionConfig& config() const noexcept { return config_; }
    const KrinonKmerDirectory& directory() const noexcept { return directory_; }
    bool alignedRows() const noexcept { return !rows_.empty(); }
    // Offline conversions verify and copy the exact mapped file generation.
    std::span<const std::uint8_t> alignedFile() const noexcept { return aligned_file_; }
    unsigned layerMask() const noexcept { return layer_mask_; }
    bool shortRow(std::uint64_t count) const noexcept {
        return alignedRows() && count >= 2 && count <= lanes::limit;
    }
    bool deepRow(std::uint64_t count) const noexcept {
        return count > lanes::limit && count <= deep_bound_;
    }
    // alignedRow() requires alignedRows() == true.
    const std::uint8_t* alignedRow(std::uint64_t code) const noexcept {
        return rows_.data() + code * lanes::rowBytes;
    }
    std::span<const std::uint8_t> deepTable() const noexcept { return deep_table_; }
    KrinonKmerEntry entry(std::uint64_t code) const noexcept { return directory_[code]; }
    SuffixInterval bucket(std::uint64_t code) const noexcept {
        const auto value = directory_[code];
        return {value.begin, value.begin + value.count};
    }
    unsigned presentPrefix(std::uint64_t code) const noexcept { return directory_[code].prefix; }
    std::span<const std::uint8_t> lcp() const noexcept { return lcp_; }
    const KrinonShortSamples* shortSamples() const noexcept { return short_samples_.get(); }
    // sampleBucket() and sample() require alignedRows() == false.
    KrinonSampleBucket sampleBucket(std::uint64_t code) const noexcept {
        if (short_samples_) return {reinterpret_cast<const std::uint8_t*>(short_samples_[code].keys), true};
        return {samples_.packedBytes().data() + code * (4ULL * config_.samples_per_bucket)};
    }
    std::uint32_t sample(std::uint64_t code, unsigned number) const noexcept {
        return sampleBucket(code)[number];
    }
    std::uint64_t suffixCount() const noexcept { return lcp_.size() - 1; }
private:
    friend class JunctionSearchTables;
    friend class KrinonExtensionBackend;
    std::span<const std::uint8_t> rows_;
    unsigned layer_mask_ = 0;
    unsigned deep_bound_ = 0;
    std::span<const std::uint8_t> deep_table_;
    IndexExtensionIdentity identity_;
    KrinonExtensionConfig config_;
    KrinonKmerDirectory directory_;
    PackedSuffixArray samples_;
    std::shared_ptr<const KrinonShortSamples[]> short_samples_;
    std::shared_ptr<const void> lcp_owner_;
    std::span<const std::uint8_t> lcp_, aligned_file_;
};

class KrinonExtensionBackend final : public IIndexExtensionBackend {
    Result<IndexExtensionLease> readRows(const std::filesystem::path&, std::string_view signature);
public:
    explicit KrinonExtensionBackend(KrinonExtensionConfig config = {}, bool rows_on_demand = false)
        : config_(config), rows_on_demand_(rows_on_demand) {}
    std::string_view backendId() const noexcept override { return krinon_search_extension_id; }
    Result<IndexExtensionLease> build(const IndexExtensionRequest&, SearchIndexLease,
                                     ReferenceLease) override;
    Result<IndexExtensionLease> load(const IndexExtensionRequest&, SearchIndexLease,
                                    ReferenceLease) override;
    Status save(const IIndexExtension&, const std::filesystem::path&) override;
    // A mapping-only view, leaving the on-disk samples and identity untouched.
    Result<IndexExtensionLease> loadCompact(const std::filesystem::path& path) {
        return read(path, false, true);
    }
    // Convert v1 indexes explicitly offline before mapping.
    Result<IndexExtensionLease> upgrade(const std::filesystem::path&, SearchIndexLease, ReferenceLease);
private:
    Result<IndexExtensionLease> read(const std::filesystem::path&, bool upgrade, bool compact = false);
    void identify(KrinonSearchExtension&);
    void buildDirectory(KrinonSearchExtension&, const SuffixArrayIndex&, const GenomeReferenceData&);
    KrinonExtensionConfig config_;
    bool rows_on_demand_;
};

} // namespace krinon::star2711b
