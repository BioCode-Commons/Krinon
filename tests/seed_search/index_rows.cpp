#include "../../index/krinon_extension.hpp"
#include "../../index/sparse_uniqueness.hpp"
#include "../../seed_search/lane_bounds.hpp"
#include "../../common/sha256.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using namespace krinon::star2711b;
namespace fs = std::filesystem;
using Byte = std::uint8_t;

void check(bool ok, const char* error) {
    if (!ok) throw std::runtime_error(error);
}

void checkRows() {
    std::array<Byte, lanes::rowBytes> row{};
    const auto put = [&](unsigned i, unsigned key) {
        row[2 * i] = Byte(key);
        row[2 * i + 1] = Byte(key >> 8);
    };
    // Check both bounds using zero-filled padding after the valid entries.
    put(0, 0xffff);
    for (unsigned n = 2; n <= lanes::capacity; ++n) {
        put(n - 1, 0xffff);
        const auto hits = lanes::bounds(row.data(), n, 0xc000, 0xffff);
        check(hits.first == 0 && hits.end == n, "short T prefix or lane mask");
    }
    check(!lanes::exactPrefix(0xf) && lanes::exactPrefix(0xe), "padded T prefix");
    check(lanes::paddedSuccessor(0x1fff) && !lanes::paddedSuccessor(0x1ffb),
          "padding can overstate a partial match only with trailing TT");
    check(lanes::prefixLength(0xfff0, 0xffff) == lanes::k + 6, "common prefix length");
    for (unsigned n = 1; n <= lanes::tail; ++n) {
        const auto completions = lanes::completions((1u << (2 * n)) - 1, n);
        check(completions.end == 65536 && completions.first == 65536 - (1u << (16 - 2 * n)),
              "upper completion boundary");
    }
    // Compare each bracket with the full sorted keys. Include ties, queries between keys, a query
    // below all samples and the final unsampled suffix.
    for (unsigned n = lanes::capacity + 1; n <= lanes::limit; ++n) {
        std::vector<unsigned> keys(n);
        for (unsigned i = 0; i < n; ++i) keys[i] = 257 * (i / 5 + 1);
        for (unsigned i = 0; i < lanes::capacity; ++i) put(i, keys[lanes::offset(i, n)]);
        for (unsigned digit = 0; digit <= 30; ++digit) {
            for (unsigned len = 1; len <= lanes::tail; ++len) {
                const auto target = lanes::completions((digit * 257) >> (16 - 2 * len), len);
                const auto hits = lanes::bounds(row.data(), lanes::capacity, target.first, target.end - 1);
                const auto range = lanes::bracket(hits, n);
                const auto l = std::lower_bound(keys.begin(), keys.end(), target.first) - keys.begin();
                const auto r = std::lower_bound(keys.begin(), keys.end(), target.end) - keys.begin();
                check(range.first <= (l ? l - 1 : 0) && range.end >= r + (r < n) && range.end <= n,
                      "sample bracket lost a possible best rank");
            }
        }
    }
}

void checkTree() {
    if constexpr (std::endian::native != std::endian::little) return;
    constexpr unsigned n = 256;
    deep::Block root{}, child{};
    root.tag = child.tag = deep::tag;
    root.size = child.size = 1;
    root.splits[0] = 28 | (1u << 9);
    root.mask = 2;
    root.children = n;
    child.splits[0] = 29 | (127u << 9);
    std::array<Byte, 2 * deep::words(n)> table{};
    std::memcpy(table.data() + 2 * n, &child, sizeof child);
    const auto put = [&](unsigned i, std::uint16_t value) {
        std::memcpy(table.data() + 2 * i, &value, 2);
    };
    put(1, 30 | (1 << 9));
    put(2, deep::terminal);
    put(128, deep::saturated);
    std::array<Byte, 16> query{};
    const auto run = [&](unsigned length = 16) {
        return deep::descend(reinterpret_cast<const Byte*>(&root), table,
                             std::span(query).first(length), n);
    };
    const auto expect = [](deep::Probe p, unsigned offset, unsigned size, bool verify) {
        check(p.offset == offset && p.count == size && p.verify == verify, "wrong tree interval");
    };
    expect(run(), 0, 1, true);
    query[14] = 2;
    expect(run(), 1, 1, true);
    check(run().last == 15, "last branching base");
    expect(run(15), 1, 127, true);
    query[15] = 2;
    expect(run(), 2, 126, false);
    query[14] = 3;
    expect(run(), 128, 128, true);
    root.children = UINT32_MAX;
    expect(run(), 0, n, false);
    root.children = 0;
    expect(run(), 0, n, false);
    root.children = n;
    root.size = deep::width + 1;
    expect(run(), 0, n, false);
    root.size = 1;
    root.splits[0] = 28;
    expect(run(), 0, n, false);
    root.splits[0] = 28 | (1u << 9);
    root.base = UINT32_MAX;
    expect(run(), 0, n, false);
}

void checkFiles(const fs::path& dir) {
    KrinonExtensionBackend backend({4, 16});
    const IndexExtensionRequest request{std::string(krinon_search_extension_id), dir / "search.ext", {}};
    for (const auto signature : {lanes::magic, deep::magic, std::string_view("KRSEARCH")}) {
        std::ofstream(request.artifact, std::ios::binary) << signature;
        check(std::holds_alternative<Failure>(backend.load(request, {}, {})), "accepted truncated header");
    }
#if defined(__unix__)
    const auto fasta = dir / "input.fa";
    std::ofstream(fasta) << ">chr1\nACGTTGTGACATGAGCGTCCTGGGAATACGAGTCAGTCCCATCTTCATGTGAACGC\n";
    const auto storage = std::get<std::shared_ptr<const GenomeStorage>>(
        readGenomeFasta(std::span(&fasta, 1), 8));
    const auto ref = std::make_shared<GenomeReferenceData>(storage, std::vector<SjdbEntry>{},
                                                           std::vector<BaseCode>{}, 0);
    const SearchIndexRequest core{"krinon-sa", dir / "index.sa",
        BackendOptions{"krinon-sa-v3", 3, {OptionProvenance{"genomeSAindexNbases", {}, {"4"}, "test"}}}};
    const auto sa = std::static_pointer_cast<const SuffixArrayIndex>(
        std::get<SearchIndexLease>(SuffixArrayIndexBackend{}.build(core, ref)));
    const auto ext = std::static_pointer_cast<const KrinonSearchExtension>(
        std::get<IndexExtensionLease>(backend.build(request, sa, ref)));
    const auto& id = sa->identity();
    const auto& ranks = sa->suffixArray();
    const auto header = SparseUniqueness::header(id.artifact_sha256, id.reference_semantic_id,
                                                sa->physicalLength(), ranks.size());
    std::string bytes(SparseUniqueness::bytes(sa->physicalLength()), char(255));
    for (std::size_t i = 0; i < ranks.size(); ++i)
        if (!(ranks[i] % SparseUniqueness::stride))
            bytes[ranks[i] / SparseUniqueness::stride] = char(std::max(ext->lcp()[i], ext->lcp()[i + 1]));
    const auto load = [&](std::string payload, bool corrupt) {
        Sha256 hash;
        hash.update(payload);
        if (corrupt) payload.back() ^= 1;
        std::ofstream(dir / SparseUniqueness::filename, std::ios::binary) << payload << hash.finish();
        SparseUniqueness index;
        index.load(*sa, *ref, *ext);
        const unsigned outside = Byte(bytes[1]);
        check(!index.unique(7, outside + 1), "non-strict LCP exclusion");
        return index.unique(7, outside + 2);
    };
    check(load(header + bytes, false), "valid sparse table disabled");
    check(!load(header + bytes, true), "corrupt sparse table enabled");
    auto stale = header;
    stale[10] ^= 1;
    check(!load(stale + bytes, false), "sparse table from another core enabled");
#endif
}
} // namespace

int main() try {
    checkRows();
    checkTree();
    const auto dir = fs::temp_directory_path() /
        ("krinon-row-test-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    check(fs::create_directory(dir), "cannot create fixture");
    checkFiles(dir);
    fs::remove_all(dir);
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
