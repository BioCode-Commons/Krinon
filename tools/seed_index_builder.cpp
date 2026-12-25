#include "seed_index_builder.hpp"
#include "seed_index_rows.hpp"
#include "layer_row.hpp"
#include "../common/binary.hpp"
#include "../common/file_identity.hpp"
#include "../common/sha256.hpp"
#include "../index/krinon_extension.hpp"
#include "../index/physical_sequence.hpp"
#include "../index/sparse_uniqueness.hpp"

#include <atomic>
#include <cerrno>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <sstream>
#include <system_error>
#include <thread>
#include <fcntl.h>
#include <sys/syscall.h>
#include <unistd.h>

namespace krinon::star2711b::seed_index {
namespace {
namespace fs = std::filesystem;
using Byte = std::uint8_t;
using Size = std::uint64_t;
constexpr Size chunk = 1 << 20;
constexpr Size rowsPerBlock = chunk / lanes::rowBytes;
constexpr Size buckets = 1ULL << (2 * lanes::k);
constexpr Size blocks = buckets / rowsPerBlock;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
template<class T> T checked(Result<T> result) {
    if (auto* failure = std::get_if<Failure>(&result)) throw std::runtime_error(failure->message);
    return std::get<T>(std::move(result));
}

template<class Worker> void parallel(unsigned threads, Worker work) {
    std::vector<std::exception_ptr> errors(threads);
    const auto run = [&](unsigned i) {
        try { work(i); } catch (...) { errors[i] = std::current_exception(); }
    };
    std::vector<std::jthread> workers;
    for (unsigned i = 1; i < threads; ++i) workers.emplace_back(run, i);
    run(0);
    for (auto& worker : workers) worker.join();
    for (const auto& error : errors) if (error) std::rethrow_exception(error);
}

// Stage both files and immutable reference links together. A concurrent
// publisher cannot replace the target or expose just one finished file.
struct Publication {
    fs::path staging;
    explicit Publication(const fs::path& output) {
        auto pattern = output.string() + ".writing.XXXXXX";
        if (!::mkdtemp(pattern.data())) throw std::system_error(errno, std::generic_category(), pattern);
        staging = pattern;
    }
    ~Publication() {
        if (!staging.empty()) {
            std::error_code ignored;
            fs::remove_all(staging, ignored);
        }
    }
    void publish(const fs::path& output) {
        if (::syscall(SYS_renameat2, AT_FDCWD, staging.c_str(), AT_FDCWD, output.c_str(), 1))
            throw std::system_error(errno, std::generic_category(), "cannot publish new directory");
        staging.clear();
    }
};

struct File {
    int fd;
    explicit File(const fs::path& path) : fd(::open(path.c_str(), O_CREAT | O_EXCL | O_RDWR, 0600)) {
        if (fd < 0) throw std::system_error(errno, std::generic_category(), path.string());
    }
    ~File() { ::close(fd); }

    void write(Size pos, const void* data, Size bytes) const {
        auto* p = static_cast<const Byte*>(data);
        while (bytes) {
            const auto n = ::pwrite(fd, p, std::min(bytes, chunk), pos);
            if (n < 0 && errno == EINTR) continue;
            require(n > 0, "seed index write failed");
            bytes -= n;
            pos += n;
            p += n;
        }
    }
    std::string digest(Size pos, Size end) const {
        Sha256 sha;
        std::vector<std::byte> buffer(chunk);
        while (pos < end) {
            const auto n = ::pread(fd, buffer.data(), std::min(end - pos, chunk), pos);
            if (n < 0 && errno == EINTR) continue;
            require(n > 0, "cannot reread seed index");
            sha.update(std::span(buffer.data(), n));
            pos += n;
        }
        return sha.finish();
    }
    void finish() { require(!::fsync(fd), "seed index sync failed"); }
};

void verifyReference(const fs::path& dir, const GenomeReferenceData& reference) {
    // Recompute the semantic ID through the canonical constructor before
    // loading the two large index files. Its temporary buffers die here.
    const auto junctions = reference.junctions();
    const auto synthetic = reference.synthetic();
    const GenomeReferenceData rebuilt(reference.storageLease(),
        std::vector<SjdbEntry>(junctions.begin(), junctions.end()),
        std::vector<BaseCode>(synthetic.begin(), synthetic.end()), reference.sjdbOverhang());
    require(rebuilt.semanticId() == reference.semanticId(), "reference semantic ID mismatch");
    // The ordinary reference loader trusts the saved semantic identifier.
    // When generation produced a file digest, verify the original bytes too.
    std::ifstream metadata(dir / "krinonGenomeParameters.txt");
    std::string line;
    while (std::getline(metadata, line)) {
        constexpr std::string_view field = "referenceSha256\t";
        if (line.starts_with(field))
            require(checked(identifyFile(dir / "reference.bin")).sha256 == line.substr(field.size()),
                    "reference file checksum mismatch");
    }
}

constexpr Size alignedHeader = 8 + 3 * 4 + 4 * (4 + 64);

void verify(const SuffixArrayIndex& core, const GenomeReferenceData& reference,
            const KrinonSearchExtension& src, bool convertDeep) {
    const auto& id = src.identity();
    if (convertDeep)
        require(id.format_version == 1 && id.format_id == "krinon-half-deep",
                "--layout layer requires a deep or hybrid source");
    else
        require(id.format_version == 3 && id.format_id == "krinon-search-extension",
                "expected a v3 search extension");
    require(core.identity().format_version == 4 && core.algorithmId() == "sais-v1" &&
            core.suffixLengthMax() >= 255 && core.suffixArray().size() == src.suffixCount(),
            "expected a v4 SAIS core with suffix length >=255");
    require(id.reference_semantic_id == reference.semanticId() && id.reference_semantic_id.size() == 64 &&
            checked(identifyFile(core.artifact())).sha256 == id.core_index_sha256,
            "reference or suffix array identity mismatch");
    if (convertDeep) {
        require(sha256(std::as_bytes(src.alignedFile().subspan(alignedHeader))) == id.artifact_sha256,
                "deep search extension checksum mismatch");
        return;
    }
    const auto& directory = src.directory();
    Sha256 hash;
    hash.update(std::to_string(directory.rankBits()) + ":" + std::to_string(directory.countBits()) + ":");
    hash.update(std::as_bytes(directory.words().packedBytes()));
    const auto bytes = (1ULL << (2 * src.config().kmer_bases)) * src.config().samples_per_bucket * 4;
    hash.update(std::as_bytes(std::span(src.sampleBucket(0).data, bytes)));
    hash.update(std::as_bytes(src.lcp()));
    require(hash.finish() == id.artifact_sha256, "search extension checksum mismatch");
}

void writeSparse(const fs::path& dir, const SuffixArrayIndex& core,
                 const KrinonSearchExtension& src, unsigned threads) {
    const auto& sa = core.suffixArray();
    const auto lcp = src.lcp();
    std::vector<Byte> table(SparseUniqueness::bytes(core.physicalLength()), 255);
    parallel(threads, [&](unsigned worker) {
        const Size end = sa.size() * (worker + 1) / threads;
        for (Size i = sa.size() * worker / threads; i < end; ++i) {
            const auto p = sa[i];
            require(p < core.physicalLength(), "invalid suffix coordinate");
            if (p % SparseUniqueness::stride) continue;
            std::atomic_ref<Byte>(table[p / SparseUniqueness::stride]).store(
                std::max(lcp[i], lcp[i+1]), std::memory_order_relaxed);
        }
    });
    const auto header = SparseUniqueness::header(src.identity().core_index_sha256,
        src.identity().reference_semantic_id, core.physicalLength(), sa.size());
    Sha256 hash;
    hash.update(header);
    hash.update(std::as_bytes(std::span(table)));
    const auto digest = hash.finish();
    File output(dir / SparseUniqueness::filename);
    output.write(0, header.data(), header.size());
    output.write(header.size(), table.data(), table.size());
    output.write(header.size() + table.size(), digest.data(), digest.size());
    output.finish();
}

struct Plan {
    unsigned bound = lanes::limit;
    std::vector<Size> offsets = std::vector<Size>(blocks + 1);

    Plan(const KrinonSearchExtension& src, bool trees) {
        std::vector<Size> histogram(deep::limit + 1);
        Size previous = 0;
        for (Size code = 0; code < buckets; ++code) {
            const auto e = src.entry(code);
            require(e.prefix <= lanes::k && e.begin <= src.suffixCount() &&
                    e.count <= src.suffixCount() - e.begin &&
                    (!e.count || (e.prefix == lanes::k && e.begin >= previous)),
                    "invalid k-mer directory");
            if (e.count) previous = e.begin + e.count;
            if (e.count <= deep::limit) ++histogram[e.count];
        }
        if (!trees) return;
        Size slots = 0;
        for (unsigned n = lanes::limit + 1; n <= deep::limit; ++n) {
            const auto more = histogram[n] * deep::words(n);
            if ((slots + more) * 2 > deep::budget) break;
            slots += more;
            bound = n;
        }
        if (!slots) { bound = lanes::limit; return; }
        // Two passes avoid a per-bucket offset array and make the output
        // independent of the number and scheduling of workers.
        for (Size b = 0; b < blocks; ++b) {
            auto position = offsets[b];
            for (Size j = 0; j < rowsPerBlock; ++j) {
                const auto n = src.entry(b * rowsPerBlock + j).count;
                if (n > lanes::limit && n <= bound) position += deep::words(n);
            }
            offsets[b+1] = position;
        }
    }
};

void writeRows(const File& out, const Plan& plan, Size rows, Size extra, unsigned threads,
               const KrinonSearchExtension& src, const PackedSuffixArray& sa,
               std::span<const Byte> text) {
    std::atomic<Size> next{};
    parallel(threads, [&](unsigned) {
        std::vector<Byte> buffer(chunk);
        std::vector<std::uint16_t> table(chunk);
        RowBuilder builder(sa, text, src.lcp());
        for (;;) {
            const auto b = next.fetch_add(1, std::memory_order_relaxed);
            if (b >= blocks) break;
            const auto first = b * rowsPerBlock;
            std::fill(buffer.begin(), buffer.end(), 0);
            Size base = plan.offsets[b], filled = 0;
            const auto flush = [&] {
                out.write(extra + 2 * base, table.data(), 2 * filled);
                base += filled;
                filled = 0;
            };
            for (Size j = 0; j < rowsPerBlock; ++j) {
                const auto e = src.entry(first + j);
                auto* row = buffer.data() + lanes::rowBytes * j;
                if (e.count < 2 || e.count > plan.bound) continue;
                if (e.count <= lanes::limit) {
                    builder.shortRow(row, e.begin, e.count);
                } else {
                    const auto size = deep::words(e.count);
                    if (filled + size > table.size()) flush();
                    builder.deepRow(row, e.begin, e.count, table.data() + filled, base + filled);
                    filled += size;
                }
            }
            flush();
            require(base == plan.offsets[b+1], "deep table size changed");
            out.write(rows + b * chunk, buffer.data(), chunk);
        }
    });
}

// The old directory, unselected rows, LCP bytes and tree are copied exactly.
// Output is streamed with pwrite, never mapped alongside the source.
void writeLayer(const fs::path& dir, const SuffixArrayIndex& core, const GenomeReferenceData& ref,
                const KrinonSearchExtension& src, unsigned threads) {
    const auto input = src.alignedFile();
    const Size rows = src.alignedRow(0) - input.data();
    const Size after = rows + lanes::rowBytes * buckets;
    File out(dir / krinon_search_extension_file);
    out.write(0, input.data(), rows);
    out.write(0, layer::magic.data(), layer::magic.size());
    constexpr std::uint32_t maskField = layer::all;
    out.write(rows - 16, &maskField, sizeof(maskField));
    Sha256 options;
    options.update(std::string(layer::magic) + ":" + src.identity().artifact_sha256 + ":" +
                   std::to_string(maskField));
    const auto optionHash = options.finish();
    out.write(alignedHeader - 64, optionHash.data(), optionHash.size());
    const auto& sa = core.suffixArray();
    const auto text = makeStarPhysicalSequence(ref, 0);
    std::atomic<Size> next{};
    parallel(threads, [&](unsigned) {
        std::vector<Byte> buffer(chunk);
        for (;;) {
            const auto block = next.fetch_add(1, std::memory_order_relaxed);
            if (block >= blocks) break;
            const auto first = block * rowsPerBlock;
            std::memcpy(buffer.data(), src.alignedRow(first), chunk);
            for (Size j = 0; j < rowsPerBlock; ++j) {
                const auto e = src.entry(first + j);
                if (!layer::group(e.count)) continue;
                require(e.prefix == lanes::k && e.begin <= sa.size() && e.count <= sa.size() - e.begin,
                        "invalid layer bucket");
                layer::encode(buffer.data() + j * lanes::rowBytes, e.count, [&](unsigned i) {
                    const auto pos = sa[e.begin + i];
                    require(pos < text.size() && text.size() - pos >= lanes::k + 4,
                            "layer suffix outside physical sequence");
                    return text.data() + pos + lanes::k;
                });
            }
            out.write(rows + block * chunk, buffer.data(), chunk);
        }
    });
    out.write(after, input.data() + after, input.size() - after);
    const auto digest = out.digest(alignedHeader, input.size());
    out.write(8 + 3 * 4 + 4, digest.data(), digest.size());
    out.finish();
}

void writeSearch(const fs::path& dir, const SuffixArrayIndex& core, const GenomeReferenceData& ref,
                 const KrinonSearchExtension& src, bool trees, unsigned threads) {
    const auto& directory = src.directory();
    require(src.config().kmer_bases == lanes::k && src.config().samples_per_bucket == lanes::samples &&
            directory.wordsPerEntry() == 1, "expected k=14, 16 samples and a one-word directory");
    const Plan plan(src, trees);
    const auto slots = plan.offsets.back();
    const auto magic = slots ? deep::magic : lanes::magic;
    Sha256 options;
    options.update(std::string(magic) + ":" + src.identity().artifact_sha256 + ":" + std::to_string(plan.bound));
    std::ostringstream h(std::ios::binary);
    h.write(magic.data(), magic.size());
    binary::put32(h, 1);
    binary::put32(h, lanes::k);
    binary::put32(h, lanes::samples);
    const Size hashAt = Size(h.tellp()) + 4;
    binary::putString(h, std::string(64, '0'));
    binary::putString(h, src.identity().core_index_sha256);
    binary::putString(h, src.identity().reference_semantic_id);
    binary::putString(h, options.finish());
    const Size payload = Size(h.tellp());
    binary::put32(h, directory.rankBits());
    binary::put32(h, directory.countBits());
    binary::put32(h, 64);
    binary::put64(h, buckets);
    File file(dir / krinon_search_extension_file);
    const auto header = h.str();
    file.write(0, header.data(), header.size());
    const auto bytes = directory.words().packedBytes();
    file.write(header.size(), bytes.data(), bytes.size());
    const Size original = header.size() + bytes.size() + 12;
    const auto rows = original + lanes::padding(original);
    const std::uint32_t bits = 16;
    const Size samples = buckets * lanes::samples;
    file.write(rows - 12, &bits, 4);
    file.write(rows - 8, &samples, 8);
    const Size lcpHeader = rows + buckets * lanes::rowBytes;
    const Size lcpSize = src.lcp().size();
    file.write(lcpHeader, &lcpSize, 8);
    file.write(lcpHeader + 8, src.lcp().data(), lcpSize);
    Size extra = lcpHeader + 8 + lcpSize;
    if (slots) {
        const std::uint32_t meta[] = {plan.bound, std::uint32_t(slots)};
        file.write(extra, meta, sizeof(meta));
        extra += sizeof(meta);
    }
    const auto text = makeStarPhysicalSequence(ref, 0);
    writeRows(file, plan, rows, extra, threads, src, core.suffixArray(), text);
    const auto digest = file.digest(payload, extra + slots * 2);
    file.write(hashAt, digest.data(), digest.size());
    file.finish();
}

} // namespace

void build(const fs::path& source, const fs::path& output, unsigned threads, Layout layout) {
    require(!source.empty() && !output.empty(), "--genomeDir and --outputDir are required");
    require(threads && threads <= 64, "--runThreadN must be between 1 and 64");
    require(std::endian::native == std::endian::little, "expected a little-endian host");
    const auto src = fs::canonical(source);
    auto target = fs::absolute(output).lexically_normal();
    if (target.filename().empty()) target = target.parent_path();
    require(!fs::exists(fs::symlink_status(target)), "output directory already exists");
    const auto parent = fs::canonical(target.parent_path());
    const auto relative = parent.lexically_relative(src);
    require(!relative.empty() && *relative.begin() == "..", "output must be outside the source directory");
    const auto extPath = src / krinon_search_extension_file;
    const auto corePath = src / "index.sa";
    // The reference file covers the stored sequence and junctions. Two
    // additional strands are needed only while generating the search rows.
    const Size refBytes = fs::file_size(src / "reference.bin");
    const Size coreBytes = fs::file_size(corePath), extBytes = fs::file_size(extPath);
    require(refBytes <= (16ULL << 30) && coreBytes <= (60ULL << 30) && extBytes <= (60ULL << 30) &&
            3*refBytes + coreBytes + extBytes + threads * 8 * chunk < (62ULL << 30),
            "input files exceed conversion memory budget");
    const auto reference = checked(loadGenomeReference(src));
    verifyReference(src, *reference);
    SuffixArrayIndexBackend backend({}, false);
    const auto core = std::static_pointer_cast<const SuffixArrayIndex>(
        checked(backend.load({"krinon-sa", corePath, {}}, reference)));
    KrinonExtensionBackend reader;
    const auto ext = std::static_pointer_cast<const KrinonSearchExtension>(
        checked(reader.load({std::string(krinon_search_extension_id), extPath, {}}, core, reference)));
    verify(*core, *reference, *ext, layout == Layout::Layer);

    Publication publication(target);
    const auto& stage = publication.staging;
    if (layout == Layout::Sparse) fs::create_symlink(extPath, stage / krinon_search_extension_file);
    else if (layout == Layout::Layer) {
        writeLayer(stage, *core, *reference, *ext, threads);
        if (fs::is_regular_file(src / SparseUniqueness::filename))
            fs::create_symlink(src / SparseUniqueness::filename, stage / SparseUniqueness::filename);
    } else writeSearch(stage, *core, *reference, *ext, layout != Layout::Lanes, threads);
    if (layout == Layout::Sparse || layout == Layout::Hybrid) writeSparse(stage, *core, *ext, threads);

    // The core loader treats its sidecar as optional provenance. Use the
    // digest verified against the actual SA, even if the old sidecar is stale.
    const auto checksum = ext->identity().core_index_sha256 + "\n";
    File sidecar(stage / "index.sa.sha256");
    sidecar.write(0, checksum.data(), checksum.size());
    sidecar.finish();
    for (const auto name : {"reference.bin", "index.sa", "krinonGenomeParameters.txt",
                            "chrLength.txt", "chrName.txt", "chrNameLength.txt", "chrStart.txt",
                            "exonGeTrInfo.tab", "exonInfo.tab", "geneInfo.tab", "transcriptInfo.tab",
                            "sjdbInfo.txt", "sjdbList.fromGTF.out.tab", "sjdbList.out.tab"})
        if (fs::is_regular_file(src / name)) fs::create_symlink(src / name, stage / name);
    publication.publish(target);
}

} // namespace krinon::star2711b::seed_index
