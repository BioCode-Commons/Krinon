#include "../common/directories.hpp"
#include "suffix_array_index.hpp"
#include "junction_insert.hpp"
#include "mapped_index_file.hpp"
#include "sais.hpp"
#include "wide_suffix_array.hpp"
#include "../reference/genome.hpp"
#include "../common/binary.hpp"
#include "../common/file_identity.hpp"
#include "../common/sha256.hpp"
#include "star_rank.hpp"
#include "physical_sequence.hpp"

#include <algorithm>
#include <atomic>
#include <bit>
#include <charconv>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <exception>
#include <fstream>
#include <limits>
#include <stdexcept>


namespace krinon::star2711b {
namespace {

std::atomic<std::uint64_t> next_index_generation{1};

Failure indexError(ErrorKind kind, std::string message) {
    return Failure{kind, Stage::Reference, std::nullopt, 1, std::move(message)};
}

struct BuildParameters {
    std::uint32_t prefix_bases = 10;
    int runThreadN = 0;
    std::uint32_t suffix_length_max=UINT32_MAX;
    std::uint64_t ram=0;
};

Result<BuildParameters> buildParameters(const BackendOptions& options) {
    if (!options.schema_id.empty() &&
        !((options.schema_id == "krinon-sa-v2" && options.schema_version == 2) ||
          (options.schema_id == "krinon-sa-v3" && options.schema_version == 3) ||
          (options.schema_id == "krinon-sa-v4" && options.schema_version == 4)))
        return indexError(ErrorKind::Config, "unsupported suffix array options schema");
    BuildParameters parameters;
    for (const auto& option : options.values) {
        if (option.resolved_tokens.size() != 1)
            return indexError(ErrorKind::Config, "invalid suffix array option: " + option.name);
        const auto& token = option.resolved_tokens[0];
        std::uint64_t value = 0;
        const auto [end, error] = std::from_chars(token.data(), token.data()+token.size(), value);
        if (error != std::errc{} || end != token.data()+token.size() || value == 0)
            return indexError(ErrorKind::Config, "invalid suffix array option: " + option.name);
        if (option.name == "genomeSAindexNbases" && value <= 15)
            parameters.prefix_bases = value;
        else if (option.name=="genomeSuffixLengthMax" && value<=UINT32_MAX)
            parameters.suffix_length_max=value;
        else if (option.name=="limitGenomeGenerateRAM")
            parameters.ram=value;
        else if (option.name == "runThreadN" && value <= 256)
            parameters.runThreadN = static_cast<int>(value);
        else return indexError(ErrorKind::Config, "unknown or out-of-range suffix array option: " +
                               option.name);
    }
    if (parameters.suffix_length_max<parameters.prefix_bases)
        return indexError(ErrorKind::Config,"genomeSuffixLengthMax shorter than genomeSAindexNbases");
    return parameters;
}

// The optional sparse prefix ranges only accelerate construction. When
// space is tight, decode prefixes directly from the final packed array.
constexpr std::size_t compactThreshold=1ULL<<20;

bool usePrefixRanges(const GenomeReferenceData& ref,const BuildParameters& options,bool builtin) {
    if (!options.ram) return true;
    const std::uint64_t length=ref.storage().forward.size()+ref.synthetic().size();
    const auto physical=2*length+80;
    const auto packed=PackedSuffixArray::requiredBytes(physical,PackedSuffixArray::widthFor(physical))+7;
    const auto directory=PackedSuffixArray::requiredBytes(StarPrefixIndex::entryCount(options.prefix_bases),
                                                          StarPrefixIndex::width(length))+7;
    const auto dense=8*(physical+1);
    const bool compact=builtin && physical>=compactThreshold;
    // In the compact path the flags and packing workspace have disjoint
    // lifetimes. The prefix scan reads packed positions after dense ranks die.
    auto packing=packed;
#if defined(__linux__)
    packing=std::min<std::uint64_t>(packed,PackedSuffixArray::packBlock*8+7);
#endif
    const auto working=compact ?
        std::max({dense+physical+std::max((physical+7)/8,packing),physical+packed,packed+directory}) :
        std::max({dense+3*physical,dense+packed,packed+directory});
    const auto resident=length+40+ref.junctions().size()*sizeof(SjdbEntry);
    const auto ranges=std::min<std::uint64_t>(physical,1ULL<<(2*options.prefix_bases))*sizeof(PrefixRange);
    if (resident+working>options.ram)
        throw std::length_error("--limitGenomeGenerateRAM too low for index tables, need "+
                                std::to_string(resident+working)+" bytes");
    return resident+(compact ? physical+packed : working)+3*ranges<=options.ram;
}

std::string optionsHash(const BuildParameters& parameters, std::string_view algorithm,
                        std::uint32_t format_version) {
    Sha256 hash;
    hash.update("krinon-sa-v"+std::to_string(format_version)+":");
    hash.update(std::to_string(parameters.prefix_bases));
    hash.update(":");
    hash.update(std::to_string(parameters.suffix_length_max));
    hash.update(":");
    hash.update(algorithm);
    return hash.finish();
}

template<class Suffixes>
std::vector<PrefixRange> buildPrefixes(std::span<const std::uint8_t> sequence,
    const Suffixes& suffixes, std::uint32_t bases, int runThreadN) {
    const auto domain = std::uint64_t{1} << (2*bases);
    auto scan = [&](std::uint64_t first, std::uint64_t last, std::uint64_t reserve) {
        std::vector<PrefixRange> result;
        result.reserve(std::min(reserve, last-first));
        for (auto i = first; i < last; ++i) {
            const auto position = suffixes[i];
            if (position + bases > sequence.size()) continue;
            std::uint64_t code = 0;
            bool valid = true;
            for (std::uint32_t j = 0; j < bases; ++j) {
                const auto symbol = sequence[position+j];
                if (symbol < 1 || symbol > 4) { valid = false; break; }
                code = (code << 2) | (symbol - 1);
            }
            if (!valid) continue;
            if (result.empty() || result.back().code != code)
                result.push_back(PrefixRange{code, i, i+1});
            else result.back().end = i+1;
        }
        return result;
    };
    int threads = 1;
#if defined(_OPENMP)
    threads = detail::suffixConstructionThreads(sequence.size(), runThreadN);
#endif
    if (threads == 1) return scan(0, suffixes.size(), domain);
    // SA chunks preserve rank order. Only a prefix spanning a chunk boundary
    // needs merging; every entry and range is identical to the serial scan.
    std::vector<std::vector<PrefixRange>> chunks(threads);
    std::vector<std::exception_ptr> errors(threads);
#if defined(_OPENMP)
    #pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int part = 0; part < threads; ++part) {
        const auto size = suffixes.size()/threads;
        const auto extra = suffixes.size()%threads;
        const auto first = size*part+std::min<std::size_t>(part, extra);
        const auto last = size*(part+1)+std::min<std::size_t>(part+1, extra);
        try { chunks[part] = scan(first, last, domain/threads+1); }
        catch (...) { errors[part] = std::current_exception(); }
    }
    std::size_t count = 0;
    for (int part = 0; part < threads; ++part) {
        if (errors[part]) std::rethrow_exception(errors[part]);
        count += chunks[part].size();
    }
    std::vector<PrefixRange> result;
    result.reserve(count);
    for (auto& chunk : chunks) {
        auto first = chunk.begin();
        if (!result.empty() && first != chunk.end() && result.back().code == first->code) {
            result.back().end = first->end;
            ++first;
        }
        result.insert(result.end(), first, chunk.end());
        std::vector<PrefixRange>().swap(chunk);
    }
    return result;
}

void writeIndex(const std::filesystem::path& path, const SuffixArrayIndex& index) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot create index: " + path.string());
    out.write("KSAI", 4);
    binary::put32(out, 4);
    binary::put32(out, index.prefixBases());
    binary::put32(out, index.suffixLengthMax());
    binary::put64(out, index.physicalLength());
    binary::put64(out, index.suffixArray().size());
    binary::put64(out, StarPrefixIndex::entryCount(index.prefixBases()));
    binary::putString(out, index.identity().reference_semantic_id);
    binary::putString(out, optionsHash(BuildParameters{index.prefixBases(),0,index.suffixLengthMax()}, index.algorithmId(), 4));
    binary::putString(out, std::string(index.algorithmId()));
    binary::put32(out, index.suffixArray().bitWidth());
    const auto packed = index.suffixArray().packedBytes();
    out.write(reinterpret_cast<const char*>(packed.data()),
              static_cast<std::streamsize>(packed.size()));
    const auto prefix = index.prefixIndex().bytes();
    out.write(reinterpret_cast<const char*>(prefix.data()),
              static_cast<std::streamsize>(prefix.size()));
    const char guard[7]{};
    out.write(guard,sizeof(guard));
    out.close();
    if (!out) throw std::runtime_error("failed writing index: " + path.string());
}

void writeChecksum(const std::filesystem::path& path, std::string_view checksum) {
    std::ofstream out(path.string() + ".sha256", std::ios::trunc);
    if (!out || !(out << checksum << '\n'))
        throw std::runtime_error("cannot write index checksum: " + path.string());
}

} // namespace

SuffixArrayIndex::SuffixArrayIndex(SearchIndexIdentity identity, ReferenceLease reference,
    std::filesystem::path artifact, std::string algorithm_id,
    std::uint32_t prefix_bases, std::uint32_t suffix_length_max,
    std::uint64_t physical_length, PackedSuffixArray suffixes,
    std::vector<PrefixRange> prefixes, StarPrefixIndex native_prefix, bool load_prefix)
    : identity_(std::move(identity)), reference_(std::move(reference)),
      artifact_(std::move(artifact)), algorithm_id_(std::move(algorithm_id)),
      prefix_bases_(prefix_bases), suffix_length_max_(suffix_length_max),
      physical_length_(physical_length), suffixes_(std::move(suffixes)),
      prefix_index_(std::move(native_prefix)) {
    if (load_prefix && prefix_index_.bytes().empty()) {
        const auto& genome=dynamic_cast<const GenomeReferenceData&>(*reference_);
        prefix_index_=StarPrefixIndex(prefix_bases_,
            genome.storage().forward.size()+genome.synthetic().size(),
            suffixes_,genome,prefixes);
    }
}

SearchIndexCapabilities SuffixArrayIndex::capabilities() const {
    return SearchIndexCapabilities{{"krinon-sa-exact-v2"}, !prefix_index_.bytes().empty()};
}

SuffixArrayIndexBackend::SuffixArrayIndexBackend(SuffixArrayBuilderLease builder, bool load_prefix)
    : builder_(builder ? std::move(builder) : std::make_shared<SaisSuffixArrayBuilder>()), load_prefix_(load_prefix) {
    if (builder_->algorithmId().empty())
        throw std::invalid_argument("suffix array builder needs an algorithm ID");
}

Result<SearchIndexLease> SuffixArrayIndexBackend::build(const SearchIndexRequest& request,
    ReferenceLease reference) {
    if (request.backend_id != backendId() || request.artifact.empty())
        return indexError(ErrorKind::Config, "suffix array backend or artifact path is invalid");
    const auto concrete = std::dynamic_pointer_cast<const GenomeReferenceData>(reference);
    if (!concrete) return indexError(ErrorKind::Config, "suffix array requires a Krinon reference");
    auto option_result = buildParameters(request.options);
    if (std::holds_alternative<Failure>(option_result))
        return std::get<Failure>(std::move(option_result));
    const auto options = std::get<BuildParameters>(option_result);
    std::vector<std::uint8_t> sequence;
    PackedSuffixArray packed;
    std::vector<PrefixRange> prefixes;
    try {
        const bool builtin=dynamic_cast<const SaisSuffixArrayBuilder*>(builder_.get());
        const bool ranges=usePrefixRanges(*concrete,options,builtin);
        sequence = makeStarPhysicalSequence(*concrete, 1);
        auto finish = [&]<class Position>(std::vector<Position> all) {
            if (all.size() != sequence.size()+1)
                throw std::runtime_error("suffix array builder returned the wrong length");
            std::size_t kept = 0;
            for (const auto position : all)
                if (position < sequence.size() && sequence[position] >= 1 && sequence[position] <= 4)
                    all[kept++] = position;
            all.resize(kept);
            if constexpr (sizeof(Position) == 8)
                detail::normalizeStarSuffixRanks64(all, sequence, concrete->storage().forward.size(),
                    concrete->synthetic().size(), options.suffix_length_max, options.runThreadN);
            else
                normalizeStarSuffixRanks(all, sequence, concrete->storage().forward.size(),
                    concrete->synthetic().size(), options.suffix_length_max);
            if (ranges)
                prefixes=buildPrefixes(sequence,std::span<const Position>(all),options.prefix_bases,options.runThreadN);
            const auto physical=sequence.size();
            std::vector<std::uint8_t>().swap(sequence);
            packed=PackedSuffixArray(all,physical);
        };
        if (builtin) {
            auto all=detail::buildSuffixArraySais64(sequence,options.runThreadN);
            if (sequence.size()<compactThreshold) {
                finish(std::move(all));
            } else {
                // The implicit sentinel has rank zero. SAIS sorts codes 1..4 ahead of N and
                // padding, placing the retained suffixes together at the front.
                const auto end=std::partition_point(all.begin()+1,all.end(),
                    [&](auto i) { return sequence[i]<=4; });
                all.resize(end-all.begin());
                detail::normalizeCompactRanks(std::span(all).subspan(1),sequence,
                    concrete->storage().forward.size(),concrete->synthetic().size(),
                    options.suffix_length_max,options.runThreadN);
                const int threads=detail::suffixConstructionThreads(sequence.size(),options.runThreadN);
                packed=PackedSuffixArray::consume(std::move(all),1,sequence.size(),threads);
                if (ranges)
                    prefixes=buildPrefixes(sequence,packed,options.prefix_bases,options.runThreadN);
                std::vector<std::uint8_t>().swap(sequence);
            }
        } else {
            // Keep existing caller-supplied 32-bit builder implementations ABI/source-compatible.
            if (sequence.size() >= std::numeric_limits<std::uint32_t>::max())
                throw std::length_error("configured custom builder only supports 32-bit positions");
            finish(builder_->build(sequence));
        }
    } catch (const std::exception& error) {
        return indexError(ErrorKind::Capacity, error.what());
    }
    auto identity = SearchIndexIdentity{"krinon-sa", "krinon-sa-v4", 4, "",
        std::string(concrete->semanticId()), optionsHash(options, builderId(), 4),
        IndexGeneration{next_index_generation.fetch_add(1)}};
    std::error_code ec;
    if (!request.artifact.parent_path().empty())
        krinon::star2711b::createRunDirectories(request.artifact.parent_path(), ec);
    if (ec) return indexError(ErrorKind::Io, "cannot create index directory: " + ec.message());
    auto index = std::make_shared<SuffixArrayIndex>(identity, reference, request.artifact,
        std::string(builderId()), options.prefix_bases, options.suffix_length_max,
        2*concrete->starGenome().size()+80, std::move(packed), std::move(prefixes));
    try { writeIndex(request.artifact, *index); }
    catch (const std::exception& error) { return indexError(ErrorKind::Io, error.what()); }
    auto file = identifyFile(request.artifact);
    if (std::holds_alternative<Failure>(file)) return std::get<Failure>(std::move(file));
    index->setArtifactSha256(std::get<FileIdentity>(file).sha256);
    try { writeChecksum(request.artifact, index->identity().artifact_sha256); }
    catch (const std::exception& error) { return indexError(ErrorKind::Io, error.what()); }
    return SearchIndexLease{std::move(index)};
}

Result<SearchIndexLease> SuffixArrayIndexBackend::load(const SearchIndexRequest& request,
    ReferenceLease reference) {
    if (request.backend_id != backendId())
        return indexError(ErrorKind::Config, "wrong index backend");
    const auto concrete = std::dynamic_pointer_cast<const GenomeReferenceData>(reference);
    if (!concrete) return indexError(ErrorKind::Config, "suffix array requires a Krinon reference");
    std::ifstream in(request.artifact, std::ios::binary);
    if (!in) return indexError(ErrorKind::Io, "cannot open index: " + request.artifact.string());
    char magic[4]{}; in.read(magic, 4);
    std::uint32_t version=0, bases=0, suffix_length_max=0, packed_width=0;
    std::uint64_t physical=0, suffix_count=0, prefix_count=0;
    std::string semantic, options_hash, algorithm_id;
    if (std::string_view(magic,4)!="KSAI" || !binary::get32(in,version) ||
        (version!=2 && version!=3 && version!=4) ||
        !binary::get32(in,bases) || bases<1 || bases>15 ||
        !binary::get32(in,suffix_length_max) ||
            suffix_length_max < bases ||
        !binary::get64(in,physical) || !binary::get64(in,suffix_count) ||
        !binary::get64(in,prefix_count) ||
        !binary::getString(in,semantic,128) || !binary::getString(in,options_hash,128) ||
        !binary::getString(in,algorithm_id,128) || algorithm_id.empty() ||
        semantic!=concrete->semanticId())
        return indexError(ErrorKind::Index, "invalid index header or reference identity");
    if (version >= 3 && !binary::get32(in, packed_width))
        return indexError(ErrorKind::Index, "truncated packed suffix array header");
    if (options_hash != optionsHash(BuildParameters{bases,0,suffix_length_max}, algorithm_id, version))
        return indexError(ErrorKind::Index, "index options hash mismatch");
    if (!request.options.schema_id.empty()) {
        auto requested = buildParameters(request.options);
        if (std::holds_alternative<Failure>(requested))
            return std::get<Failure>(std::move(requested));
        const auto expected = std::get<BuildParameters>(requested);
        if (bases != expected.prefix_bases || suffix_length_max!=expected.suffix_length_max)
            return indexError(ErrorKind::Index, "index build options do not match request");
    }
    std::error_code ec;
    const auto bytes = std::filesystem::file_size(request.artifact, ec);
    const auto header_bytes = in.tellg();
    const auto forward_size = concrete->storage().forward.size();
    const auto synthetic_size = concrete->synthetic().size();
    constexpr auto max_reference_bases =
        (std::numeric_limits<std::uint64_t>::max()-80)/2;
    if (forward_size > max_reference_bases ||
        synthetic_size > max_reference_bases-forward_size)
        return indexError(ErrorKind::Capacity, "reference length exceeds index format");
    const std::uint64_t expected_physical =
        2 * (std::uint64_t(forward_size) + std::uint64_t(synthetic_size)) + 80;
    if (ec || header_bytes < 0 || physical != expected_physical ||
        physical == 0 ||
        (version == 2 && physical >= static_cast<std::uint64_t>(
            std::numeric_limits<std::int32_t>::max())) ||
        suffix_count > physical || (version<4 && prefix_count > suffix_count) ||
        (version==4 && prefix_count!=StarPrefixIndex::entryCount(bases)) ||
        (version >= 3 && packed_width != PackedSuffixArray::widthFor(physical)))
        return indexError(ErrorKind::Index, "invalid index lengths or packed width");
    if (suffix_count > std::numeric_limits<std::size_t>::max() ||
        prefix_count > std::numeric_limits<std::size_t>::max() /
            sizeof(PrefixRange))
        return indexError(ErrorKind::Index, "index lengths exceed addressable memory");
    std::uint64_t suffix_bytes = 0;
    if (version == 2) {
        if (suffix_count > std::numeric_limits<std::uint64_t>::max()/4)
            return indexError(ErrorKind::Index, "legacy suffix array size overflow");
        suffix_bytes = 4*suffix_count;
    } else {
        try {
            suffix_bytes = PackedSuffixArray::requiredBytes(
                static_cast<std::size_t>(suffix_count),
                static_cast<std::uint8_t>(packed_width));
        } catch (const std::invalid_argument&) {
            return indexError(ErrorKind::Index, "packed suffix array size overflow");
        }
    }
    const auto prefix_bytes=version==4 ? PackedSuffixArray::requiredBytes(
        prefix_count,StarPrefixIndex::width(forward_size+synthetic_size)) : 24*prefix_count;
    const auto expected_bytes=static_cast<std::uint64_t>(header_bytes)+suffix_bytes+prefix_bytes;
    const bool prefix_guard=version==4 && bytes==expected_bytes+7;
    if (header_bytes < 0 ||
        static_cast<std::uint64_t>(header_bytes) > bytes ||
        suffix_bytes > bytes-static_cast<std::uint64_t>(header_bytes) ||
        prefix_bytes > bytes-static_cast<std::uint64_t>(header_bytes)-suffix_bytes ||
        (bytes != expected_bytes && !prefix_guard))
        return indexError(ErrorKind::Index, "invalid index lengths");
    if (suffix_bytes > static_cast<std::uint64_t>(
            std::numeric_limits<std::streamsize>::max()) ||
        prefix_count > static_cast<std::uint64_t>(
            std::numeric_limits<std::streamsize>::max()) / sizeof(PrefixRange))
        return indexError(ErrorKind::Index, "index payload exceeds stream limits");
    using Clock=std::chrono::steady_clock;
    const auto read_started=Clock::now();
    const auto mapping=version==4 ? MappedIndexFile::open(request.artifact,bytes, load_prefix_ ? bytes :
        static_cast<std::uint64_t>(header_bytes)+suffix_bytes+7) : nullptr;
    PackedSuffixArray suffixes;
    try {
        if (mapping) {
            suffixes=PackedSuffixArray::fromView(packed_width,suffix_count,
                std::span(mapping->data,mapping->size).subspan(static_cast<std::size_t>(header_bytes)),mapping);
            in.seekg(suffix_bytes,std::ios::cur);
            if (!in) return indexError(ErrorKind::Index,"invalid mapped SA offset");
        } else if (version >= 3) {
            // fromBytes appends seven bytes for safe unaligned word loads.
            // Reserve them before reading: growing an exact-size human SA
            // would allocate and copy another ~26 GB merely to add padding.
            std::vector<std::uint8_t> payload(static_cast<std::size_t>(suffix_bytes)+7);
            payload.resize(static_cast<std::size_t>(suffix_bytes));
            in.read(reinterpret_cast<char*>(payload.data()),
                    static_cast<std::streamsize>(payload.size()));
            if (!in) return indexError(ErrorKind::Index, "truncated packed suffix array");
            suffixes = PackedSuffixArray::fromBytes(
                static_cast<std::uint8_t>(packed_width),
                static_cast<std::size_t>(suffix_count), std::move(payload));
        } else {
            std::vector<std::uint32_t> legacy(static_cast<std::size_t>(suffix_count));
            if constexpr (std::endian::native == std::endian::little)
                in.read(reinterpret_cast<char*>(legacy.data()),
                        static_cast<std::streamsize>(legacy.size() * sizeof(std::uint32_t)));
            else for (auto& position : legacy)
                if (!binary::get32(in, position))
                    return indexError(ErrorKind::Index, "truncated legacy suffix array");
            if (!in) return indexError(ErrorKind::Index, "truncated legacy suffix array");
            suffixes = PackedSuffixArray(legacy, physical);
        }
    } catch (const std::exception& error) {
        return indexError(ErrorKind::Index, error.what());
    }
    const auto prefix_started=Clock::now();
    std::vector<PrefixRange> prefixes;
    StarPrefixIndex native_prefix;
    if (!load_prefix_) {
        in.seekg(prefix_bytes, std::ios::cur);
    } else if (version==4) {
        try {
            if (mapping && prefix_guard) {
                native_prefix=StarPrefixIndex::fromView(bases,forward_size+synthetic_size,
                    std::span(mapping->data,mapping->size).subspan(
                        static_cast<std::size_t>(header_bytes)+suffix_bytes),mapping);
            } else {
                std::vector<std::uint8_t> payload(prefix_bytes+7);
                payload.resize(prefix_bytes);
                in.read(reinterpret_cast<char*>(payload.data()),payload.size());
                if (!in) return indexError(ErrorKind::Index,"truncated STAR prefix index");
                native_prefix=StarPrefixIndex::fromBytes(bases,forward_size+synthetic_size,
                    std::move(payload));

            }
        } catch (const std::exception& e) { return indexError(ErrorKind::Index,e.what()); }
    } else {
    prefixes.resize(static_cast<std::size_t>(prefix_count));
    if constexpr (std::endian::native == std::endian::little)
        in.read(reinterpret_cast<char*>(prefixes.data()),
                static_cast<std::streamsize>(prefixes.size() * sizeof(PrefixRange)));
    else for (auto& entry : prefixes)
        if (!binary::get64(in,entry.code) || !binary::get64(in,entry.begin) ||
            !binary::get64(in,entry.end))
            return indexError(ErrorKind::Index, "truncated prefix index");
    if (!in) return indexError(ErrorKind::Index, "truncated prefix index");
    }
    // The sidecar records optional build provenance. Alignment relies on the index itself,
    // independently of sidecar age or presence.
    std::ifstream provenance(request.artifact.string() + ".sha256");
    std::string artifact_digest;
    std::getline(provenance, artifact_digest);
    if (std::getenv("KRINON_INDEX_LOAD_TIMING")) {
        const auto seconds=[](auto a, auto b) { return std::chrono::duration<double>(b-a).count(); };
        std::cerr << "index_load_seconds sa_read=" << seconds(read_started,prefix_started)
            << " prefix_read=" << seconds(prefix_started,Clock::now()) << '\n';
    }
    if (mapping) mapping->ready(load_prefix_ && prefix_guard ? bytes :
        static_cast<std::uint64_t>(header_bytes)+suffix_bytes+7);
    auto identity = SearchIndexIdentity{"krinon-sa",
        "krinon-sa-v"+std::to_string(version), version,
        std::move(artifact_digest), semantic, options_hash,
        IndexGeneration{next_index_generation.fetch_add(1)}};
    return SearchIndexLease{std::make_shared<const SuffixArrayIndex>(std::move(identity),
        std::move(reference), request.artifact, algorithm_id, bases, suffix_length_max, physical,
        std::move(suffixes), std::move(prefixes), std::move(native_prefix), load_prefix_)};
}

Status SuffixArrayIndexBackend::save(const ISearchIndex& source,
    const std::filesystem::path& target) {
    const auto* index = dynamic_cast<const SuffixArrayIndex*>(&source);
    if (!index) return indexError(ErrorKind::Config, "cannot save another index backend");
    if (index->prefixIndex().bytes().empty())
        return indexError(ErrorKind::Config, "load the full core index before exporting STAR prefix data");
    // Export the in-memory layout as v4, including indexes loaded from v2/v3. Publish the
    // temporary file after a successful write to preserve the source on failure.
    const auto temporary=std::filesystem::path(target.string()+".writing");
    try {
        writeIndex(temporary,*index);
        auto file=identifyFile(temporary);
        if (std::holds_alternative<Failure>(file)) return std::get<Failure>(std::move(file));
        const auto hash=std::get<FileIdentity>(file).sha256;
        std::filesystem::rename(temporary,target);
        writeChecksum(target,hash);
    } catch (const std::exception& error) { return indexError(ErrorKind::Io,error.what()); }
    return std::monostate{};
}

Result<SearchIndexLease> SuffixArrayIndexBackend::updateAnnotations(
    SearchIndexLease previous, ReferenceLease updated, const BackendOptions& options) {
    auto base=std::dynamic_pointer_cast<const SuffixArrayIndex>(previous);
    auto next=std::dynamic_pointer_cast<const GenomeReferenceData>(updated);
    if (!base || !next) return indexError(ErrorKind::Config,"invalid junction insertion inputs");
    auto old=std::dynamic_pointer_cast<const GenomeReferenceData>(base->reference_);
    if (!old) return indexError(ErrorKind::Config,"missing original reference");
    if (old->semanticId()==next->semanticId()) return previous;
    const auto parsed=buildParameters(options);
    if (const auto* e=std::get_if<Failure>(&parsed)) return *e;
    try {
        return detail::insertJunctions(*base,*old,next,IndexGeneration{next_index_generation.fetch_add(1)},
            std::max(1,std::get<BuildParameters>(parsed).runThreadN));
    } catch (const std::exception& e) { return indexError(ErrorKind::Index,e.what()); }
}

} // namespace krinon::star2711b
