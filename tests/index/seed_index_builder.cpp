#include "../../tools/seed_index_builder.hpp"
#include "../../tools/seed_index_rows.hpp"
#include "../../index/krinon_extension.hpp"
#include "../../index/sparse_uniqueness.hpp"
#include "../../common/sha256.hpp"

#include <array>
#include <chrono>
#include <fstream>
#include <iostream>

using namespace krinon::star2711b;
namespace fs = std::filesystem;
using Byte = std::uint8_t;

namespace {
void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
template<class T> T checked(Result<T> result) {
    if (auto* e = std::get_if<Failure>(&result)) throw std::runtime_error(e->message);
    return std::get<T>(std::move(result));
}

// Exercise the production row encoder without materializing all 4^14 rows.
void rows() {
    constexpr unsigned n = 4096, stride = 32;
    std::vector<std::uint32_t> positions(n);
    std::vector<Byte> text(stride * n), lcp(n + 1);
    for (unsigned i = 0; i < n; ++i) {
        positions[i] = i * stride;
        for (unsigned j = 0; j < 6; ++j)
            text[positions[i] + lanes::k + j] = (i >> (10 - 2*j)) & 3;
        if (i) lcp[i] = lanes::k + (12 - std::bit_width(i ^ (i-1))) / 2;
    }
    PackedSuffixArray sa(positions, text.size());
    seed_index::RowBuilder builder(sa, text, lcp);
    std::array<Byte,lanes::rowBytes> row{};
    builder.shortRow(row.data(), 0, lanes::capacity);
    for (unsigned i = 0; i < lanes::capacity; ++i)
        check(deep::get<std::uint16_t>(row.data() + 2*i) == i*16, "wrong complete key");
    builder.shortRow(row.data(), 0, 128);
    for (unsigned i = 0; i < lanes::capacity; ++i)
        check(deep::get<std::uint16_t>(row.data() + 2*i) == i*128, "wrong sampled key");

    constexpr unsigned base = 7;
    std::vector<std::uint16_t> words(base + deep::words(n));
    builder.deepRow(row.data(), 0, n, words.data() + base, base);
    std::span<const Byte> table(reinterpret_cast<const Byte*>(words.data()), words.size()*2);
    for (unsigned i = 0; i < n; ++i) {
        const auto query = std::span(text).subspan(positions[i], 20);
        const auto exact = deep::descend(row.data(), table, query, n);
        check(exact.verify && exact.offset == i && exact.count == 1, "wrong deep leaf");
        const auto shortHit = deep::descend(row.data(), table, query.first(15), n);
        check(shortHit.verify && shortHit.count == n/4 && shortHit.offset == (i & ~1023u),
              "wrong deep prefix");
    }
    text[positions[128] + lanes::k] = 5;
    lcp[128] = lanes::k;
    builder.shortRow(row.data(), 127, 2);
    check(deep::get<std::uint16_t>(row.data() + 2) == 65535, "missing terminal padding");
    builder.deepRow(row.data(), 0, 129, words.data() + base, base);
    const auto probe = deep::descend(row.data(), table, std::span(text).first(20), 129);
    check(!probe.verify && probe.count == 129, "terminal did not fall back");
}

void sparse() {
    const auto root = fs::temp_directory_path() / ("krinon-seed-builder-" +
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    check(fs::create_directory(root), "temporary directory already exists");
    struct Cleanup {
        fs::path root;
        ~Cleanup() { std::error_code ec; fs::remove_all(root, ec); }
    } cleanup{root};
    const auto src = root / "source", dest = root / "index";
    const std::array files{root / "small.fa"};
    std::ofstream(files.front()) << ">chr1\nACGTAGACCCCATTGATGATTTGCAAATGGTCTGANCGCATCAATTGC\n";
    auto storage = checked(readGenomeFasta(files, 8));
    auto ref = std::make_shared<GenomeReferenceData>(storage, std::vector<SjdbEntry>{}, std::vector<BaseCode>{}, 0);
    checked(saveGenomeReference(*ref, src));
    const auto core = std::static_pointer_cast<const SuffixArrayIndex>(
        checked(SuffixArrayIndexBackend().build({"krinon-sa", src / "index.sa",
            {"krinon-sa-v4", 4, {{"genomeSAindexNbases", {}, {"4"}, "test"},
                                  {"runThreadN", {}, {"1"}, "test"}}}}, ref)));
    KrinonExtensionBackend backend({4,16});
    const auto ext = std::static_pointer_cast<const KrinonSearchExtension>(
        checked(backend.build({}, core, ref)));
    checked(backend.save(*ext, src / krinon_search_extension_file));
    std::ofstream(src / "krinon-tail8.ext") << "stale";
    fs::remove(src / "index.sa.sha256");
    seed_index::build(src, dest, 2, seed_index::Layout::Sparse);
    std::string checksum;
    std::ifstream(dest / "index.sa.sha256") >> checksum;
    check(checksum == core->identity().artifact_sha256 && !fs::exists(src / "index.sa.sha256"),
          "missing core digest or modified source");
    check(!fs::exists(dest / "krinon-tail8.ext") && fs::equivalent(src / "index.sa", dest / "index.sa"),
          "unexpected reference links");
    const auto& sa = core->suffixArray();
    std::vector<Byte> expected(SparseUniqueness::bytes(core->physicalLength()), 255);
    for (std::size_t i = 0; i < sa.size(); ++i)
        if (!(sa[i] % SparseUniqueness::stride))
            expected[sa[i] / SparseUniqueness::stride] = std::max(ext->lcp()[i], ext->lcp()[i+1]);
    auto content = SparseUniqueness::header(core->identity().artifact_sha256,
        core->identity().reference_semantic_id, core->physicalLength(), sa.size());
    content.append(reinterpret_cast<const char*>(expected.data()), expected.size());
    Sha256 hash;
    hash.update(content);
    content += hash.finish();
    std::ifstream input(dest / SparseUniqueness::filename, std::ios::binary);
    check(std::string(std::istreambuf_iterator<char>(input), {}) == content, "wrong uniqueness table");
    const auto rejected = [&](const fs::path& path, seed_index::Layout layout) {
        try { seed_index::build(src, path, 1, layout); }
        catch (const std::exception&) { return true; }
        return false;
    };
    check(rejected(dest, seed_index::Layout::Sparse) && fs::exists(dest / SparseUniqueness::filename),
          "overwrote existing output");
    check(rejected(root / "bad", seed_index::Layout::Hybrid) && !fs::exists(root / "bad"),
          "published unsupported k");
    // Change a base while preserving the reference's stored semantic ID.
    {
        std::fstream data(src / "reference.bin", std::ios::in | std::ios::out | std::ios::binary);
        data.seekp(-69, std::ios::end); // Last padding base before the encoded ID.
        data.put(char(1));
        check(bool(data), "failed to alter reference fixture");
    }
    check(rejected(root / "corrupt", seed_index::Layout::Sparse), "accepted corrupt reference");
    for (const auto& file : fs::directory_iterator(root))
        check(!file.path().filename().string().starts_with("bad.writing."), "stale staging directory");
}
}

int main() try {
    rows();
    sparse();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
