#include "krinon_extension.hpp"
#include "mapped_index_file.hpp"
#include "suffix_text.hpp"
#include "../common/binary.hpp"
#include "../common/sha256.hpp"

#include <algorithm>
#include <bit>
#include <fstream>
#include <stdexcept>

namespace krinon::star2711b {
namespace {

Failure extensionError(std::string message) {
    return {ErrorKind::Index, Stage::Reference, {}, 1, std::move(message)};
}

void writePacked(std::ostream& out, const PackedSuffixArray& values) {
    binary::put32(out, values.bitWidth());
    binary::put64(out, values.size());
    const auto bytes = values.packedBytes();
    out.write(reinterpret_cast<const char*>(bytes.data()), bytes.size());
}

// Stream bounded chunks of the dense source so only the compact sample table stays resident.
bool readShortSamples(std::istream& in, KrinonShortSamples* rows, std::uint64_t buckets) {
    constexpr std::uint64_t block = 1 << 16;
    auto buffer = std::make_unique_for_overwrite<std::uint8_t[]>(std::min(block, buckets) * 64);
    for (std::uint64_t first = 0; first < buckets; first += block) {
        const auto count = std::min(block, buckets - first);
        if (!in.read(reinterpret_cast<char*>(buffer.get()), count * 64)) return false;
        for (std::size_t i = 0; i < count; ++i)
            for (unsigned j = 0; j < 16; ++j) {
                const auto pos = 64 * i + 4 * j;
                if constexpr (KrinonShortSamples::bits == 8)
                    rows[first + i].keys[j] = buffer[pos + 3];
                else
                    rows[first + i].keys[j] = (unsigned(buffer[pos + 3]) << 8) | buffer[pos + 2];
            }
    }
    return true;
}

bool readPacked(std::istream& in, PackedSuffixArray& values,
                const std::shared_ptr<MappedIndexFile>& mapping) {
    std::uint32_t width;
    std::uint64_t count;
    if (!binary::get32(in, width) || !binary::get64(in, count) || width == 0 || width > 64)
        return false;
    const auto payload = PackedSuffixArray::requiredBytes(count, width);
    if (mapping) {
        const auto offset = static_cast<std::size_t>(in.tellg());
        if (offset > mapping->size || mapping->size - offset < payload + 7) return false;
        // At least eight metadata bytes follow each packed table. They supply the readable guard
        // for word loads. The mask keeps just the requested value bits.
        values = PackedSuffixArray::fromView(width, count,
            std::span(mapping->data, mapping->size).subspan(offset), mapping);
        in.seekg(payload, std::ios::cur);
        return bool(in);
    }
    std::vector<std::uint8_t> bytes;
    bytes.reserve(payload + 7);
    bytes.resize(payload);
    if (!in.read(reinterpret_cast<char*>(bytes.data()), bytes.size())) return false;
    values = PackedSuffixArray::fromBytes(width, count, std::move(bytes));
    return true;
}

} // namespace

KrinonKmerDirectory KrinonKmerDirectory::fromWords(unsigned rank_bits, unsigned count_bits,
    PackedSuffixArray words) {
    KrinonKmerDirectory result;
    result.rank_bits_ = rank_bits;
    result.count_bits_ = count_bits;
    result.count_offset_ = 4 + rank_bits;
    result.stride_ = (4 + rank_bits + count_bits + 63) / 64;
    result.rank_mask_ = ~std::uint64_t{0} >> (64 - rank_bits);
    result.count_mask_ = ~std::uint64_t{0} >> (64 - count_bits);
    result.words_ = std::move(words);
    return result;
}

KrinonKmerDirectory KrinonKmerDirectory::zeroed(std::size_t count, unsigned rank_bits, unsigned count_bits) {
    return fromWords(rank_bits, count_bits,
        PackedSuffixArray::zeroed(count * ((4 + rank_bits + count_bits + 63) / 64), 64));
}

void KrinonKmerDirectory::set(std::uint64_t code, KrinonKmerEntry entry) {
    const auto position = code * stride_;
    if (stride_ == 1) {
        words_.set(position, entry.prefix | (entry.begin << 4) | (entry.count << count_offset_));
        return;
    }
    const auto field = [&](unsigned offset, unsigned width, std::uint64_t mask, std::uint64_t value) {
        const auto shift = offset % 64;
        const auto target = position + offset / 64;
        words_.set(target, (words_[target] & ~(mask << shift)) | (value << shift));
        if (width + shift > 64)
            words_.set(target + 1, (words_[target + 1] & ~(mask >> (64 - shift))) | (value >> (64 - shift)));
    };
    field(0, 4, 15, entry.prefix);
    field(4, rank_bits_, rank_mask_, entry.begin);
    field(count_offset_, count_bits_, count_mask_, entry.count);
}

KrinonKmerDirectory KrinonKmerDirectory::pack(const PackedSuffixArray& starts,
    const PackedSuffixArray& counts, const PackedSuffixArray& lengths) {
    std::uint64_t maximum = 0;
    for (auto count : counts) maximum = std::max(maximum, count);
    auto result = zeroed(starts.size(), starts.bitWidth(), std::max(1u, unsigned(std::bit_width(maximum))));
    for (std::uint64_t code = 0; code < starts.size(); ++code)
        result.set(code, {starts[code], counts[code], unsigned(lengths[code])});
    return result;
}

void KrinonExtensionBackend::identify(KrinonSearchExtension& out) {
    Sha256 payload;
    payload.update(std::to_string(out.directory_.rankBits()) + ":" + std::to_string(out.directory_.countBits()) + ":");
    payload.update(std::as_bytes(out.directory_.words().packedBytes()));
    payload.update(std::as_bytes(out.samples_.packedBytes()));
    payload.update(std::as_bytes(out.lcp_));
    out.identity_.format_version = 3;
    out.identity_.artifact_sha256 = payload.finish();
}

void KrinonExtensionBackend::buildDirectory(KrinonSearchExtension& out,
    const SuffixArrayIndex& index, const GenomeReferenceData& genome) {
    const auto& sa = index.suffixArray();
    const auto buckets = 1ULL << (2 * out.config_.kmer_bases);
    const auto width = std::max(1u, static_cast<unsigned>(std::bit_width(sa.size())));
    auto starts = PackedSuffixArray::zeroed(buckets, width);
    auto counts = PackedSuffixArray::zeroed(buckets, width);
    auto lengths = PackedSuffixArray::zeroed(buckets, 4);
    std::uint64_t previous_code = 0;
    std::uint64_t active_code = 0, active_begin = 0, active_count = 0;
    const auto flush = [&] {
        if (active_count) {
            starts.set(active_code, active_begin);
            counts.set(active_code, active_count);
            lengths.set(active_code, out.config_.kmer_bases);
            active_count = 0;
        }
    };
    for (std::uint64_t rank = 0; rank < sa.size(); ++rank) {
        const auto common = out.lcp_[rank];
        auto code = previous_code;
        auto length = out.config_.kmer_bases;
        if (common < out.config_.kmer_bases) {
            const auto text = suffixText(genome, sa[rank]);
            code = 0;
            length = 0;
            while (length < out.config_.kmer_bases && text[length] < 4) {
                code = (code << 2) | text[length];
                ++length;
            }
        }
        if (length != out.config_.kmer_bases) {
            flush();
            const auto first = code << (2 * (out.config_.kmer_bases - length));
            if (length > lengths[first]) {
                lengths.set(first, length);
                starts.set(first, rank);
            }
            continue;
        }
        previous_code = code;
        if (active_count && code != active_code) flush();
        if (active_count == 0) { active_code = code; active_begin = rank; }
        ++active_count;
    }
    flush();
    // Empty buckets retain the first rank of their longest matching prefix. Include both full
    // k-mers and partial suffixes ending at N or padding.
    for (std::uint64_t code = 1; code < buckets; ++code) {
        const auto common = out.config_.kmer_bases - (unsigned(std::bit_width(code ^ (code-1))) + 1) / 2;
        const auto prefix = std::min<std::uint64_t>(lengths[code-1], common);
        if (prefix > lengths[code] || (prefix && prefix == lengths[code] && starts[code-1] < starts[code])) {
            lengths.set(code, prefix);
            starts.set(code, starts[code-1]);
        }
    }
    for (std::uint64_t code = buckets - 1; code; --code) {
        const auto common = out.config_.kmer_bases - (unsigned(std::bit_width(code ^ (code-1))) + 1) / 2;
        const auto prefix = std::min<std::uint64_t>(lengths[code], common);
        if (prefix > lengths[code-1] || (prefix && prefix == lengths[code-1] && starts[code] < starts[code-1])) {
            lengths.set(code-1, prefix);
            starts.set(code-1, starts[code]);
        }
    }
    // Propagation finds a witness for the best prefix. Normalize empty entries
    // to that prefix's first completion, so their stored rank is its left edge.
    for (std::uint64_t code = 0; code < buckets; ++code) {
        if (counts[code] == 0 && lengths[code]) {
            const auto shift = 2 * (out.config_.kmer_bases - lengths[code]);
            starts.set(code, starts[(code >> shift) << shift]);
        }
    }
    out.directory_ = KrinonKmerDirectory::pack(starts, counts, lengths);
}

Result<IndexExtensionLease> KrinonExtensionBackend::build(
    const IndexExtensionRequest&, SearchIndexLease core, ReferenceLease reference) {
    const auto& index = static_cast<const SuffixArrayIndex&>(*core);
    const auto& genome = static_cast<const GenomeReferenceData&>(*reference);
    const auto& sa = index.suffixArray();
    auto extension = std::make_shared<KrinonSearchExtension>();
    auto& out = *extension;
    out.config_ = config_;
    const auto buckets = 1ULL << (2 * config_.kmer_bases);
    out.samples_ = PackedSuffixArray::zeroed(buckets * config_.samples_per_bucket, 32);
    auto lcp = std::make_shared<std::vector<std::uint8_t>>(sa.size() + 1);
    out.lcp_owner_ = lcp;
    out.lcp_ = *lcp;
    SuffixText previous{};
    for (std::uint64_t rank = 0; rank < sa.size(); ++rank) {
        const auto text = suffixText(genome, sa[rank]);
        unsigned common = 0;
        if (rank)
            while (common < 255 && text[common] < 4 && text[common] == previous[common]) ++common;
        (*lcp)[rank] = common;
        previous = text;
    }
    buildDirectory(out, index, genome);
    for (std::uint64_t code = 0; code < buckets; ++code) {
        const auto range = out.bucket(code);
        const auto count = range.end - range.begin;
        if (count <= config_.samples_per_bucket) continue;
        for (unsigned sample = 0; sample < config_.samples_per_bucket; ++sample) {
            const auto text = suffixText(genome, sa[range.begin + sample * count / config_.samples_per_bucket]);
            std::uint32_t encoded = 0;
            for (unsigned offset = 0; offset < 16; ++offset) {
                const auto base = text[config_.kmer_bases + offset];
                if (base >= 4) {
                    // Ambiguous bases and separators sort after all canonical completions.
                    const auto remaining = 2 * (16 - offset);
                    encoded = static_cast<std::uint32_t>((std::uint64_t(encoded) << remaining) |
                        ((1ULL << remaining) - 1));
                    break;
                }
                encoded = (encoded << 2) | base;
            }
            out.samples_.set(code * config_.samples_per_bucket + sample, encoded);
        }
    }
    Sha256 options;
    options.update(std::to_string(config_.kmer_bases) + ":" + std::to_string(config_.samples_per_bucket));
    out.identity_ = {std::string(krinon_search_extension_id), "krinon-search-extension", 3,
        {}, core->identity().artifact_sha256,
        core->identity().reference_semantic_id, options.finish()};
    identify(out);
    return IndexExtensionLease(std::move(extension));
}

Status KrinonExtensionBackend::save(const IIndexExtension& extension,
                                   const std::filesystem::path& path) {
    if (static_cast<const KrinonSearchExtension&>(extension).alignedRows())
        return extensionError("cannot serialize alternate rows as KRSEARCH v3");
    const auto& value = static_cast<const KrinonSearchExtension&>(extension);
    if (value.short_samples_) return extensionError("cannot serialize a compact runtime view");
    // Publish the completed file by replacing the destination. Existing readers keep their
    // mappings of the previous inode.
    const auto temporary = std::filesystem::path(path.string() + ".writing");
    std::ofstream out(temporary, std::ios::binary);
    out.write("KRSEARCH", 8);
    binary::put32(out, 3);
    binary::put32(out, value.config_.kmer_bases);
    binary::put32(out, value.config_.samples_per_bucket);
    const auto& id = value.identity_;
    for (const auto* text : {&id.artifact_sha256, &id.core_index_sha256,
                            &id.reference_semantic_id, &id.build_options_sha256})
        binary::putString(out, *text);
    binary::put32(out, value.directory_.rankBits());
    binary::put32(out, value.directory_.countBits());
    writePacked(out, value.directory_.words());
    writePacked(out, value.samples_);
    binary::put64(out, value.lcp_.size());
    out.write(reinterpret_cast<const char*>(value.lcp_.data()), value.lcp_.size());
    out.close();
    if (!out) return extensionError("cannot write search extension: " + path.string());
    std::error_code error;
    std::filesystem::rename(temporary, path, error);
    if (error) return extensionError("cannot write search extension: " + path.string());
    return std::monostate{};
}

Result<IndexExtensionLease> KrinonExtensionBackend::load(
    const IndexExtensionRequest& request, SearchIndexLease, ReferenceLease) {
    return read(request.artifact, false);
}

Result<IndexExtensionLease> KrinonExtensionBackend::upgrade(const std::filesystem::path& path,
    SearchIndexLease core, ReferenceLease reference) {
    auto loaded = read(path, true);
    if (auto* error = std::get_if<Failure>(&loaded)) return *error;
    auto extension = std::make_shared<KrinonSearchExtension>(
        static_cast<const KrinonSearchExtension&>(*std::get<IndexExtensionLease>(loaded)));
    if (extension->identity_.core_index_sha256 != core->identity().artifact_sha256 ||
        extension->identity_.reference_semantic_id != reference->view().semantic_id)
        return extensionError("search extension does not match the upgrade reference/core");
    buildDirectory(*extension, static_cast<const SuffixArrayIndex&>(*core),
                   static_cast<const GenomeReferenceData&>(*reference));
    identify(*extension);
    return IndexExtensionLease(std::move(extension));
}

Result<IndexExtensionLease> KrinonExtensionBackend::read(const std::filesystem::path& path, bool upgrade, bool compact) {
    std::ifstream in(path, std::ios::binary);
    auto extension = std::make_shared<KrinonSearchExtension>();
    auto& out = *extension;
    std::array<char, 8> magic{};
    std::uint32_t version;
    in.read(magic.data(), magic.size());
    const std::string_view signature(magic.data(), magic.size());
    if (signature == lanes::magic || signature == deep::magic || signature == layer::magic) {
        if (upgrade) return extensionError("only KRSEARCH files support prefix upgrades");
        return readRows(path, signature);
    }
    if (std::string_view(magic.data(), magic.size()) != "KRSEARCH" ||
        !binary::get32(in, version) || (version != 1 && version != 2 && version != 3) ||
        !binary::get32(in, out.config_.kmer_bases) ||
        !binary::get32(in, out.config_.samples_per_bucket) ||
        out.config_.kmer_bases == 0 || out.config_.kmer_bases > 15 || out.config_.samples_per_bucket == 0)
        return extensionError("cannot read search extension header: " + path.string());
    if (version != 3 && !upgrade)
        return extensionError("search extension requires offline prefix-boundary conversion: krinon-build-search-extension --genomeDir " +
            path.parent_path().string() + " --upgrade");
    auto& id = out.identity_;
    id.backend_id = krinon_search_extension_id;
    id.format_id = "krinon-search-extension";
    id.format_version = version;
    for (auto* text : {&id.artifact_sha256, &id.core_index_sha256,
                       &id.reference_semantic_id, &id.build_options_sha256})
        if (!binary::getString(in, *text)) return extensionError("truncated search extension identity");
    std::uint32_t rank_bits = 0, count_bits = 0;
    if (version != 1 && (!binary::get32(in, rank_bits) || !binary::get32(in, count_bits) ||
        !rank_bits || rank_bits > 64 || !count_bits || count_bits > 64))
        return extensionError("invalid k-mer directory widths");
    const auto tables_begin = in.tellg();
    in.seekg(0, std::ios::end);
    const auto file_size = in.tellg();
    in.seekg(tables_begin);
    const auto buckets = std::uint64_t{1} << (2 * out.config_.kmer_bases);
    const auto word_count = buckets * ((4 + rank_bits + count_bits + 63) / 64);
    compact = compact && version == 3 && out.config_.samples_per_bucket == 16;
    // Map just the directory when converting. Both packed headers are 12
    // bytes; the second also supplies the directory's readable guard.
    const auto mapped_size = compact ? std::uint64_t(tables_begin) + 12 + word_count * 8 + 12 : 0;
    if (compact && (file_size < 0 || mapped_size + buckets * 64 + 8 > std::uint64_t(file_size)))
        return extensionError("truncated compact search extension");
    const auto mapping = file_size > 0 ? MappedIndexFile::open(path, file_size, mapped_size) : nullptr;
    PackedSuffixArray starts, counts, lengths;
    if (version == 1) {
        for (auto* array : {&starts, &counts, &lengths, &out.samples_})
            if (!readPacked(in, *array, mapping)) return extensionError("truncated search extension table");
    } else {
        PackedSuffixArray words;
        if (!readPacked(in, words, mapping) || words.bitWidth() != 64 || words.size() != word_count)
            return extensionError("cannot read packed k-mer directory");
        out.directory_ = KrinonKmerDirectory::fromWords(rank_bits, count_bits, std::move(words));
        if (compact) {
            std::uint32_t width;
            std::uint64_t count;
            if (!binary::get32(in, width) || width != 32 || !binary::get64(in, count) || count != buckets * 16)
                return extensionError("invalid compact search extension samples");
            auto rows = std::make_shared_for_overwrite<KrinonShortSamples[]>(buckets);
            if (!readShortSamples(in, rows.get(), buckets))
                return extensionError("truncated compact search extension samples");
            out.short_samples_ = std::move(rows);
        } else if (!readPacked(in, out.samples_, mapping)) return extensionError("truncated search extension samples");
    }
    if (!compact && (out.samples_.bitWidth() != 32 ||
        out.samples_.size() != buckets * out.config_.samples_per_bucket))
        return extensionError("invalid fixed-width search extension samples");
    std::uint64_t size;
    if (!binary::get64(in, size)) return extensionError("missing search extension LCP");
    if (compact) {
        if (!size || size > std::uint64_t(file_size - in.tellg())) return extensionError("invalid compact LCP size");
        auto lcp = std::make_shared_for_overwrite<std::uint8_t[]>(size);
        if (!in.read(reinterpret_cast<char*>(lcp.get()), size)) return extensionError("truncated search extension LCP");
        out.lcp_ = {lcp.get(), size};
        out.lcp_owner_ = std::move(lcp);
    } else if (mapping) {
        const auto offset = static_cast<std::size_t>(in.tellg());
        if (offset > mapping->size || size > mapping->size - offset)
            return extensionError("truncated search extension LCP");
        out.lcp_owner_ = mapping;
        out.lcp_ = std::span(mapping->data + offset, size);
        mapping->ready(mapping->size);
    } else {
        auto lcp = std::make_shared<std::vector<std::uint8_t>>(size);
        if (!in.read(reinterpret_cast<char*>(lcp->data()), size))
            return extensionError("truncated search extension LCP");
        out.lcp_owner_ = lcp;
        out.lcp_ = *lcp;
    }
    if (version == 1) {
        out.directory_ = KrinonKmerDirectory::pack(starts, counts, lengths);
    }
    return IndexExtensionLease(std::move(extension));
}

// Alternate layouts place aligned 32-byte rows after the v3 directory. Read the header and tables
// from the same mapped inode so they belong to one generation even during a concurrent
// replacement.
Result<IndexExtensionLease> KrinonExtensionBackend::readRows(const std::filesystem::path& path,
                                                             std::string_view signature) {
    using Size = std::uint64_t;
    constexpr Size buckets = Size{1} << (2 * lanes::k);
    constexpr Size header = 8 + 3 * 4 + 4 * (4 + 64); // four SHA-256 strings
    constexpr Size directory = header + 8 + 12;
    constexpr Size unaligned = directory + buckets * 8 + 12;
    constexpr Size rows = unaligned + lanes::padding(unaligned);
    constexpr Size lcp = rows + buckets * lanes::rowBytes + 8;
    std::error_code ec;
    const auto bytes = std::filesystem::file_size(path, ec);
    if (ec || bytes <= lcp || bytes > lcp + (1ULL << 34) + deep::budget + 9 ||
        std::endian::native != std::endian::little || sizeof(std::size_t) < 8)
        return extensionError("unsupported or truncated aligned search extension");
    std::shared_ptr<MappedIndexFile> file;
    try {
        // Capped searches read the directory and LCP tables directly.
        file = MappedIndexFile::open(path, bytes, 0, rows_on_demand_);
    } catch (const std::runtime_error& error) {
        return extensionError(error.what());
    }
    if (!file) return extensionError("cannot map aligned search extension: " + path.string());
    const auto* data = file->data;
    const auto u32 = [&](Size i) { return deep::get<std::uint32_t>(data + i); };
    const auto u64 = [&](Size i) { return deep::get<Size>(data + i); };
    const bool trees = signature != lanes::magic;
    if (std::memcmp(data, signature.data(), 8) || u32(8) != 1 ||
        u32(12) != lanes::k || u32(16) != lanes::samples)
        return extensionError("invalid aligned search header");
    auto extension = std::make_shared<KrinonSearchExtension>();
    auto& out = *extension;
    out.config_ = {lanes::k, lanes::samples};
    auto& id = out.identity_;
    id.backend_id = krinon_search_extension_id;
    id.format_id = trees ? "krinon-half-deep" : "krinon-half-lanes";
    if (signature == layer::magic) {
        // The last four padding bytes before the row dimensions store the
        // group mask. The released format always converts all three groups.
        static_assert(rows >= unaligned + 4);
        out.layer_mask_ = u32(rows - 16);
        if (out.layer_mask_ != layer::all)
            return extensionError("invalid layer mask");
        id.format_id = layer::format;
    }
    id.format_version = 1;
    Size offset = 20;
    for (auto* field : {&id.artifact_sha256, &id.core_index_sha256,
                        &id.reference_semantic_id, &id.build_options_sha256}) {
        if (u32(offset) != 64) return extensionError("invalid aligned extension identity");
        field->assign(reinterpret_cast<const char*>(data + offset + 4), 64);
        if (field->find_first_not_of("0123456789abcdef") != std::string::npos)
            return extensionError("invalid aligned extension digest");
        offset += 68;
    }
    const auto rank_bits = u32(header), count_bits = u32(header + 4);
    if (!rank_bits || rank_bits >= 60 || !count_bits || count_bits > 60 - rank_bits ||
        u32(directory - 12) != 64 || u64(directory - 8) != buckets ||
        u32(rows - 12) != 16 || u64(rows - 8) != buckets * lanes::samples)
        return extensionError("invalid aligned directory or sample dimensions");
    const Size size = u64(lcp - 8);
    if (!size || size > bytes - lcp || size - 1 > ((Size{1} << rank_bits) - 1) ||
        data[lcp] || data[lcp + size - 1])
        return extensionError("invalid aligned LCP length or sentinel");
    const Size remaining = bytes - lcp - size;
    if (trees) {
        if (remaining < 8) return extensionError("missing deep table header");
        out.deep_bound_ = u32(lcp + size);
        const Size extra = 2ULL * u32(lcp + size + 4);
        if (out.deep_bound_ <= lanes::limit || out.deep_bound_ > deep::limit ||
            !extra || extra > deep::budget || extra != remaining - 8)
            return extensionError("invalid deep table dimensions");
        out.deep_table_ = {data + lcp + size + 8, extra};
    } else if (remaining) {
        return extensionError("unexpected trailing data in lane extension");
    }
    const std::span all(data, file->size);
    out.directory_ = KrinonKmerDirectory::fromWords(rank_bits, count_bits,
        PackedSuffixArray::fromView(64, buckets, all.subspan(directory), file));
    out.aligned_file_ = all;
    out.rows_ = all.subspan(rows, buckets * lanes::rowBytes);
    out.lcp_owner_ = file;
    out.lcp_ = all.subspan(lcp, size);
    file->ready(file->size);
    return IndexExtensionLease(std::move(extension));
}

} // namespace krinon::star2711b
