#include "../../runtime/reference_service.hpp"
#include "equivalence.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../seed_search/krinon_search.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../window/star_window.hpp"
#include "../../window/krinon_window.hpp"
#include "../../common/binary.hpp"
#include "../../common/sha256.hpp"
#include "../../index/sparse_uniqueness.hpp"
#include <cstdlib>
#include "../../index/suffix_text.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
using namespace krinon::star2711b;
std::string windows(const WindowBatch& batch);
namespace {
template<class T> T checked(Result<T> result) {
    if (std::holds_alternative<Failure>(result))
        throw std::runtime_error(std::get<Failure>(result).message);
    return std::get<T>(std::move(result));
}
void checked(Status result) {
    if (std::holds_alternative<Failure>(result))
        throw std::runtime_error(std::get<Failure>(result).message);
}
void checkShiftedDelivery(std::shared_ptr<const SuffixArrayIndex> index,
                          std::shared_ptr<const GenomeReferenceData> reference,
                          std::shared_ptr<const SeedSearchPlan> plan) {
    // Replay the same three-base shift on both strands of a chromosome
    // and of the first synthetic junction, independently of sparse sampling.
    struct Replay final : ISuffixSeedSearch {
        std::vector<SuffixSeedPiece> pieces;
        Status search(const MappingRead&, SuffixSeedSearchResult& out) const override {
            out.pieces = pieces;
            return std::monostate{};
        }
    };
    auto replay = std::make_unique<Replay>();
    const auto real = reference->storage().forward.size();
    const auto sj = 2 * real + 40;
    const auto reverse_end = sj + 2 * reference->synthetic().size() + 20;
    const auto& sa = index->suffixArray();
    for (const auto p : std::array<std::uint64_t, 4>{0, 2 * real + 20 - 27, sj, reverse_end - 27}) {
        std::uint64_t rank = 0;
        while (rank < sa.size() && sa[rank] != p) ++rank;
        if (rank == sa.size()) throw std::runtime_error("missing shifted seed fixture rank");
        replay->pieces.push_back({3, 24, 0, 1, rank, rank, 0, 3});
    }
    auto finder = makeSuffixSeedFinder(index, reference, plan, std::move(replay), "shift-test");
    auto work = checked(finder->createWorkspace({}, {}));
    auto read = prepareSingleFastq("@shift", std::string(27, 'A'), std::string(27, 'I'), 0);
    SeedBatch batch{};
    checked(finder->find(read.mapping.view(), *work, batch));
    const auto& junction = reference->junctions().front();
    for (unsigned i = 0; i < 4; ++i) {
        const auto handle = batch.seeds.at(i).occurrences;
        const auto strand = i % 2 ? Orientation::Reverse : Orientation::Forward;
        const auto start = i % 2 ? 0u : 3u;
        const auto donor = reference->sjdbOverhang() - start;
        const auto first = i < 2 ? start : junction.reported_intron.begin.value - donor;
        const auto count = i < 2 ? 1u : 2u;
        unsigned seen = 0;
        const auto check = [&](const SeedHitBlock& b, Orientation orientation) {
            const auto position = seen ? junction.acceptor_sequence_begin.value : first;
            const auto length = i < 2 ? 24 : seen ? 24 - donor : donor;
            if (orientation != strand || b.genome_start.value != position || b.length != length)
                throw std::runtime_error("shifted seed projected to the wrong block");
            ++seen;
            return true;
        };
        const auto finish = [&] {
            if (seen != count) throw std::runtime_error("wrong number of shifted seed blocks");
            seen = 0;
        };
        auto cursor = checked(batch.occurrences->open(handle));
        SeedHitPage page{};
        checked(cursor->next(1, page));
        for (const auto& hit : page.hits)
            for (const auto& block : hit.blocks) check(block, hit.orientation);
        finish();
        checked(batch.occurrences->visitBlocks(handle, check));
        finish();
        checked(batch.occurrences->visitIntervalBlocks(handle, {0, real - 1, strand}, check));
        finish();
    }
}

std::string snapshot(const StarSeedSearchResult& result, bool metadata_only = false) {
    std::ostringstream out;
    const auto& c = result.counters;
    out << result.map_marker << ':' << c.all_alignments << ':' << c.unique_alignments
        << ':' << c.multiple_alignments << ':' << c.min_multimaps << ':' << c.min_multimap_length
        << ':' << c.max_unique_length << ':' << c.no_good_piece_length;
    for (const auto& split : result.splits)
        out << '|' << split.read.begin.value << ',' << split.read.end.value << ',' << int(split.mate);
    if (metadata_only) return out.str();
    for (const auto& p : result.pieces)
        out << ';' << p.read_start << ',' << p.length << ',' << p.direction << ',' << p.multiplicity
            << ',' << p.sa_begin << ',' << p.sa_end << ',' << p.fragment << ',' << p.sa_shift;
    return out.str();
}

IndexExtensionLease checkStorage(KrinonExtensionBackend& backend,
    const IndexExtensionRequest& request, SearchIndexLease index, ReferenceLease reference,
    IndexExtensionLease built) {
    auto loaded = checked(backend.load(request, index, reference));
    const auto& expected = static_cast<const KrinonSearchExtension&>(*built);
    const auto& actual = static_cast<const KrinonSearchExtension&>(*loaded);
    for (std::uint64_t code = 0; code < (1ULL << (2 * expected.config().kmer_bases)); ++code) {
        const auto a = expected.bucket(code), b = actual.bucket(code);
        if (a.begin != b.begin || a.end != b.end ||
            expected.presentPrefix(code) != actual.presentPrefix(code))
            throw std::runtime_error("extension directory round trip differs");
        for (unsigned sample = 0; sample < expected.config().samples_per_bucket; ++sample)
            if (expected.sample(code, sample) != actual.sample(code, sample))
                throw std::runtime_error("extension sample round trip differs");
    }
    if (expected.suffixCount() != actual.suffixCount())
        throw std::runtime_error("extension LCP size differs");
    for (std::uint64_t rank = 0; rank <= expected.suffixCount(); ++rank)
        if (expected.lcp()[rank] != actual.lcp()[rank])
            throw std::runtime_error("extension LCP round trip differs");

    const auto read = [](const std::filesystem::path& path) {
        std::ifstream in(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(in), {});
    };
    const auto bytes = read(request.artifact);
    if (actual.identity().format_version != 3)
        throw std::runtime_error("extension did not use the interleaved format");
    const auto saved = request.artifact.parent_path() / "roundtrip.ext";
    checked(backend.save(*loaded, saved));
    if (bytes != read(saved)) throw std::runtime_error("mapped save changed extension bytes");
    checked(backend.save(*loaded, request.artifact));
    if (bytes != read(request.artifact))
        throw std::runtime_error("saving onto a mapped artifact changed extension bytes");

    // Truncate metadata, each packed payload and the LCP tail in turn. The loader must detect
    // truncation before exposing an out-of-range accessor.
    std::vector<std::size_t> cuts{0, 7, 19};
    std::istringstream metadata(bytes, std::ios::binary);
    metadata.seekg(20);
    std::string identity;
    for (unsigned i = 0; i < 4; ++i) {
        binary::getString(metadata, identity);
        cuts.push_back(static_cast<std::size_t>(metadata.tellg()) - 1);
    }
    cuts.push_back(static_cast<std::size_t>(metadata.tellg()) + 7);
    metadata.seekg(8, std::ios::cur); // rank/count widths precede the directory words.
    for (unsigned i = 0; i < 2; ++i) {
        cuts.push_back(static_cast<std::size_t>(metadata.tellg()) + 11);
        std::uint32_t width;
        std::uint64_t count;
        binary::get32(metadata, width);
        binary::get64(metadata, count);
        metadata.seekg(PackedSuffixArray::requiredBytes(count, width), std::ios::cur);
        cuts.push_back(static_cast<std::size_t>(metadata.tellg()) - 1);
    }
    cuts.push_back(static_cast<std::size_t>(metadata.tellg()) + 7);
    cuts.push_back(bytes.size() - 1);
    auto truncated = request;
    truncated.artifact = request.artifact.parent_path() / "truncated.ext";
    for (const auto size : cuts) {
        {
            std::ofstream out(truncated.artifact, std::ios::binary);
            out.write(bytes.data(), size);
        }
        if (!std::holds_alternative<Failure>(backend.loadCompact(truncated.artifact)))
            throw std::runtime_error("compact view accepted a truncated extension");
        if (!std::holds_alternative<Failure>(backend.load(truncated, index, reference)))
            throw std::runtime_error("truncated extension accepted at " + std::to_string(size));
    }
    auto retained = std::make_shared<KrinonSearchExtension>(actual);
    loaded.reset();
    built.reset();
    std::filesystem::remove(request.artifact);
    // The caller runs every seed/window query using only this surviving owner.
    return retained;
}

void checkDirectory() {
    std::mt19937_64 random(82331);
    for (const auto rank_bits : {1u, 4u, 33u, 36u, 60u, 64u}) {
        for (const auto count_bits : {1u, 20u, 24u, 33u, 60u, 64u}) {
            auto directory = KrinonKmerDirectory::zeroed(19, rank_bits, count_bits);
            const auto rank_mask = ~std::uint64_t{0} >> (64 - rank_bits);
            const auto count_mask = ~std::uint64_t{0} >> (64 - count_bits);
            std::array<KrinonKmerEntry, 19> values;
            for (unsigned round = 0; round < 3; ++round) {
                for (unsigned i = 0; i < values.size(); ++i) {
                    values[i] = {round == 0 ? rank_mask : random() & rank_mask,
                                 round == 0 ? count_mask : random() & count_mask, unsigned(random() & 15)};
                    directory.set(i, values[i]);
                }
                for (unsigned i = 0; i < values.size(); ++i) {
                    const auto actual = directory[i];
                    if (actual.begin != values[i].begin || actual.count != values[i].count || actual.prefix != values[i].prefix)
                        throw std::runtime_error("interleaved directory field capacity/overwrite differs");
                }
            }
            auto copied = directory;
            auto moved = std::move(copied);
            if (moved[18].count != values[18].count)
                throw std::runtime_error("interleaved directory ownership differs");
        }
    }
}

void checkUpgrade(KrinonExtensionBackend& backend, const IndexExtensionRequest& request,
    SearchIndexLease index, ReferenceLease reference, const KrinonSearchExtension& extension) {
    const auto count = 1ULL << (2 * extension.config().kmer_bases);
    const auto width = std::max(1u, unsigned(std::bit_width(extension.suffixCount())));
    auto starts = PackedSuffixArray::zeroed(count, width);
    auto counts = PackedSuffixArray::zeroed(count, width);
    auto lengths = PackedSuffixArray::zeroed(count, 4);
    auto samples = PackedSuffixArray::zeroed(count * extension.config().samples_per_bucket, 32);
    for (std::uint64_t code = 0; code < count; ++code) {
        const auto value = extension.entry(code);
        starts.set(code, value.count ? value.begin : 0); counts.set(code, value.count); lengths.set(code, value.prefix);
        for (unsigned j = 0; j < extension.config().samples_per_bucket; ++j)
            samples.set(code * extension.config().samples_per_bucket + j, extension.sample(code, j));
    }
    for (const auto version : {1u, 2u}) {
    auto legacy = request;
    legacy.artifact = request.artifact.parent_path() / "legacy.ext";
    {
        std::ofstream out(legacy.artifact, std::ios::binary);
        out.write("KRSEARCH", 8);
        binary::put32(out, version); binary::put32(out, extension.config().kmer_bases);
        binary::put32(out, extension.config().samples_per_bucket);
        const auto& id = extension.identity();
        for (const auto* text : {&id.artifact_sha256, &id.core_index_sha256, &id.reference_semantic_id, &id.build_options_sha256})
            binary::putString(out, *text);
        const auto directory = KrinonKmerDirectory::pack(starts, counts, lengths);
        std::vector<const PackedSuffixArray*> arrays;
        if (version == 1) arrays = {&starts, &counts, &lengths, &samples};
        else {
            binary::put32(out, directory.rankBits());
            binary::put32(out, directory.countBits());
            arrays = {&directory.words(), &samples};
        }
        for (const auto* array : arrays) {
            binary::put32(out, array->bitWidth()); binary::put64(out, array->size());
            const auto bytes = array->packedBytes();
            out.write(reinterpret_cast<const char*>(bytes.data()), bytes.size());
        }
        binary::put64(out, extension.suffixCount() + 1);
        for (std::uint64_t rank = 0; rank <= extension.suffixCount(); ++rank)
            out.put(char(extension.lcp()[rank]));
    }
    if (!std::holds_alternative<Failure>(backend.load(legacy, index, reference)))
        throw std::runtime_error("runtime silently converted a legacy extension");
    auto upgraded = checked(backend.upgrade(legacy.artifact, index, reference));
    if (upgraded->identity().artifact_sha256 != extension.identity().artifact_sha256)
        throw std::runtime_error("offline upgrade changed directory/sample/LCP identity");
    checked(backend.save(*upgraded, legacy.artifact));
    auto loaded = checked(backend.load(legacy, index, reference));
    if (loaded->identity().format_version != 3)
        throw std::runtime_error("offline upgrade did not persist v3");
    }
}
void checkUniqueEnds(const std::filesystem::path& directory) {
    std::mt19937_64 rng(4871);
    const auto random = [&](unsigned length) {
        std::string result;
        for (unsigned i = 0; i < length; ++i) result += "ACGT"[rng() & 3];
        return result;
    };
    const auto clean = random(151), left = random(151), right = random(151), border = random(255);
    const auto long_read = random(510);
    const auto fasta = directory / "ends.fa";
    // At L=151 the shortest piece spans 40 bases. Duplicate that end while preserving a unique
    // full-length occurrence.
    {
        std::ofstream f(fasta);
        f << ">unique\n" << clean << "\n>left\n" << left << "\n>right\n" << right
          << "\n>prefix\n" << left.substr(0, 40) << "\n>suffix\n" << right.substr(111)
          << "\n>border\n" << border << '\n'
          << ">long1\n" << long_read << "\n>long2\n" << long_read
          << "\n>branch\n" << long_read.substr(0, 255) << (long_read[255] == 'C' ? 'A' : 'C')
          << "\n>repeat\n" << std::string(305, 'A') << '\n';
    }
    GenomeReferenceService references;
    auto built = checked(references.buildBase(ReferenceBuildRequest{{fasta}, directory / "ends",
        BackendOptions{"krinon-reference-v1", 1,
            {OptionProvenance{"genomeChrBinNbits", {}, {"8"}, "test"}}}}));
    auto reference = std::static_pointer_cast<const GenomeReferenceData>(built.lease);
    SuffixArrayIndexBackend backend;
    auto index = std::static_pointer_cast<const SuffixArrayIndex>(checked(backend.build(
        {"krinon-sa", directory / "ends/index.sa", BackendOptions{"krinon-sa-v3", 3,
            {OptionProvenance{"genomeSAindexNbases", {}, {"4"}, "test"}}}}, reference)));
    KrinonExtensionBackend extensions({4, 16});
    auto extension = std::static_pointer_cast<const KrinonSearchExtension>(checked(
        extensions.build({}, index, reference)));
    KrinonSeedSearch search(index, reference, extension,
        SeedConfig{50, 0, 1.0, 10000, 1000, 12, 5, 10, 0});
    StarSeedSearch baseline(index, reference, search.config());
    const auto check = [&](std::string query, bool simple) {
        auto read = prepareSingleFastq("@ends", query, std::string(query.size(), 'I'), 0);
        SuffixSeedSearchResult all, reduced;
        checked(search.search(read.mapping.view(), all));
        checked(search.searchImpl(read.mapping.view(), reduced, true));
        // Merged reads retain all short seeds and the exact original SA
        // direction and ranks, including the deliberately duplicated ends.
        SuffixSeedSearchResult expected, ordered;
        checked(baseline.search(read.mapping.view(), expected));
        checked(search.searchOrdered(read.mapping.view(), ordered));
        if (snapshot(ordered) != snapshot(expected))
            throw std::runtime_error("ordered search changed STAR seed directions, ranks or counters");
        if (all.pieces.size() < 2 || all.pieces.front().length != query.size() ||
            all.pieces.front().multiplicity != 1)
            throw std::runtime_error("expected a unique whole hit and shorter seeds");
        const bool unique = std::all_of(all.pieces.begin(), all.pieces.end(),
            [](const auto& p) { return p.multiplicity == 1; });
        if (unique != simple) throw std::runtime_error("wrong end-piece multiplicity");
#ifndef KRINON_LEGACY_SEED_SEARCH
        if (simple && reduced.pieces.size() != 1)
            throw std::runtime_error("unique ends did not take the shortcut");
#endif
        if (simple && reduced.pieces.size() == 1) {
            if (reduced.pieces.front().sa_begin != all.pieces.front().sa_begin ||
                reduced.pieces.front().length != query.size() || reduced.map_marker)
                throw std::runtime_error("missing original whole hit");
        } else if (snapshot(reduced) != snapshot(all))
            throw std::runtime_error("a repeated end must keep all seed occurrences");
    };
    for (auto query : {clean, left, right, border}) {
        const bool simple = query == clean || query == border;
        check(query, simple);
        std::reverse(query.begin(), query.end());
        for (auto& base : query) base = base == 'A' ? 'T' : base == 'C' ? 'G' : base == 'G' ? 'C' : 'A';
        check(query, simple);
    }

    // Observe the fallback itself: equal output alone would also pass if
    // every merged read went through STAR.
    struct CountingStar final : StarSeedSearch {
        using StarSeedSearch::StarSeedSearch;
        mutable unsigned calls = 0;
        Status search(const MappingRead& read, SuffixSeedSearchResult& out) const override {
            ++calls;
            return StarSeedSearch::search(read, out);
        }
    };
    const auto check_merged = [&](const std::string& query, bool fallback, unsigned limit = 10000) {
        auto config = search.config();
        config.seedMultimapNmax = limit;
        auto plan = std::make_shared<SeedSearchPlan>(SeedSearchPlan{
            {SeedContract::Star2711bEquivalent, HitOrder::Star2711b, true, true, true, 1,
             std::string(star_seed_search_domain)}, {}, config, {}});
        auto star = std::make_unique<CountingStar>(index, reference, config);
        const auto* counter = star.get();
        auto merged = makeMergedSeedFinder(
            makeSuffixSeedFinder(index, reference, plan,
                std::make_unique<KrinonSeedSearch>(index, reference, extension, config), "krinon-seed-v1"),
            makeSuffixSeedFinder(index, reference, plan, std::move(star), "star-2.7.11b-seed-v1"));
        auto work = checked(merged->createWorkspace({}, {}));
        auto read = prepareSingleFastq("@merge", query, std::string(query.size(), 'I'), 0);
        SeedBatch batch{};
        checked(merged->find(read.mapping.view(), *work, batch));
        const auto expected = checked(StarSeedSearch(index, reference, config).search(read.mapping.view()));
        if (counter->calls != unsigned(fallback) || batch.delivery.hit_order != HitOrder::Star2711b ||
            batch.markers.legacy_map_marker != expected.map_marker || batch.seeds.size() != expected.pieces.size())
            throw std::runtime_error("incorrect merged seed fallback or delivery");
    };
    check_merged(left, false);
    check_merged(border, false);
    check_merged(left, true, 1); // Only the duplicated 40-base prefix exceeds the limit.
    check_merged(right.substr(0, 75) + "N" + right.substr(76), true);
#ifdef KRINON_KEEP_SHORT_MERGED_SEEDS
    check_merged(border + "A", true);
#else
    check_merged(border + "A", false);
    for (const auto n : {256u, 257u, 290u, 510u}) {
        auto query = long_read.substr(0, n);
        for (unsigned strand = 0; strand < 2; ++strand) {
            check_merged(query, false);
            auto input = prepareSingleFastq("@long", query, std::string(n, 'I'), 0);
            SuffixSeedSearchResult ordered, expected;
            checked(search.searchOrdered(input.mapping.view(), ordered));
            checked(baseline.search(input.mapping.view(), expected));
            if (snapshot(ordered) != snapshot(expected))
                throw std::runtime_error("long merged suffix range differs from STAR");
            std::reverse(query.begin(), query.end());
            for (auto& b : query) b = b == 'A' ? 'T' : b == 'T' ? 'A' : b == 'C' ? 'G' : 'C';
        }
    }
    check_merged(long_read + "A", true);
    check_merged(long_read.substr(0, 300) + "N", true);
    check_merged(std::string(256, 'A'), true);
#endif

    // A whole first mate can skip its initial reverse walk. The second
    // mate's offset changes STAR's condition, so that walk still contributes
    // to the counters even if the seed is ultimately deduplicated.
    KrinonSeedSearch::FirstMateCache cache;
    KrinonSeedSearch::FirstMateCache paired_cache;
    SuffixSeedSearchResult reused, paired;
    const auto check_pair = [&](const std::string& a, const std::string& b) {
        auto input = preparePairedFastq("@ends/1", a, std::string(a.size(), 'I'),
            "@ends/2", b, std::string(b.size(), 'I'), 0);
        SuffixSeedSearchResult expected, actual, windows;
        checked(baseline.search(input.mapping.view(), expected));
        checked(search.search(input.mapping.view(), actual));
        checked(search.searchImpl(input.mapping.view(), windows, true));
        checked(search.searchImpl(input.mapping.view(), reused, false, &cache));
        if (snapshot(reused) != snapshot(actual) || cache.valid != (a.find('N') == std::string::npos))
            throw std::runtime_error("first mate reuse changed native seed stream");
        if (snapshot(expected, true) != snapshot(actual, true) ||
            !test::sameSeeds(expected, actual, *index, *reference) ||
            snapshot(windows) != snapshot(actual))
            throw std::runtime_error("paired whole hits changed counters or occurrences");
        checked(search.searchImpl(input.mapping.view(), paired, false, &paired_cache, 8));
        SuffixSeedSearchResult uncached;
        checked(search.searchImpl(input.mapping.view(), uncached, false, nullptr, 8));
        if (snapshot(uncached) != snapshot(paired))
            throw std::runtime_error("second mate reuse changed seed order or suffix intervals");
        if (snapshot(paired, true) != snapshot(actual, true))
            throw std::runtime_error("paired window delivery changed seed counters or markers");
        if (a == left && b == right && snapshot(paired) != snapshot(actual))
            throw std::runtime_error("paired window delivery lost repeated end occurrences");
    };
    check_pair(clean, border);
    check_pair(clean, right); // Shorter R2 changes no_good_piece_length.
    check_pair(clean, std::string(151, 'N'));
    check_pair(clean, border);
    check_pair(border, clean);
    check_pair(left, clean); // Same R2, different R1 and repeat counts.
    check_pair(right, clean);
    check_pair(right.substr(0, 70), clean); // Changed spacer position.
    check_pair(left, clean.substr(0, 73) + "N" + clean.substr(74));
    check_pair(right, clean);
    check_pair(left, clean.substr(0, 149) + "AA"); // Same prefix only.
    check_pair(right, clean.substr(0, 149) + "AA");
    check_pair(left, right);
    check_pair(clean, left.substr(0, 40)); // One start, repeated full hit.
    check_pair(clean.substr(0, 49), right.substr(111));
    check_pair(clean.substr(0, 67) + "N" + clean.substr(68),
               border.substr(0, 113) + "N" + border.substr(114));

    // A whole ordinary hit and all its unique subpieces are redundant
    // only if they fit a single bin. Keep the raw delivery intact in both
    // cases, including opposite orientations and mixed multiplicities.
    auto plan = std::make_shared<SeedSearchPlan>(SeedSearchPlan{
        {SeedContract::Star2711bEquivalent, HitOrder::BackendNative, true, true, true, 1,
         std::string(star_seed_search_domain)}, {}, search.config(), {}});
    auto finder = makeSuffixSeedFinder(index, reference, plan,
        std::make_unique<KrinonSeedSearch>(index, reference, extension, search.config()), "krinon-seed-v1");
    auto work = checked(finder->createWorkspace({}, {}));
    auto original = checked(makeStarWindowBuilder(reference));
    auto reduced = checked(makeKrinonWindowBuilder(reference));
    const auto reverseComplement = [](std::string seq) {
        std::reverse(seq.begin(), seq.end());
        for (auto& base : seq) base = base == 'A' ? 'T' : base == 'C' ? 'G' : base == 'G' ? 'C' : 'A';
        return seq;
    };
    const auto reversed = reverseComplement(clean);

    // Compare direct two-anchor projection with independent STAR visits. At eight bases per bin,
    // 72 is within the default distance and 80 exceeds it.
    const WindowConfig standard{50, 3, 5, reference->starGenome().size() / 8 + 1,
                                9, 4, 2, 10, 100, 0, 0};
    auto checkAnchors = [&](WindowConfig config) {
        auto sw = checked(original->createWorkspace(config, reference->view(), {}, {}));
        auto kw = checked(reduced->createWorkspace(config, reference->view(), {}, {}));
        WindowBatch expected, actual;
        SeedBatch seeds;
        const auto testPair = [&](const std::string& a, const std::string& b, bool stop = false) {
            auto input = preparePairedFastq("@anchor/1", a, std::string(a.size(), 'I'),
                "@anchor/2", b, std::string(b.size(), 'I'), 0);
            const auto& read = input.mapping.view();
            checked(finder->findForPairedWindows(read, *work, seeds, config.winBinNbits));
            if (seeds.seeds.size() != 2 || seeds.seeds[0].multiplicity.value != 1 ||
                seeds.seeds[1].multiplicity.value != 1)
                throw std::runtime_error("expected two unique ordinary seeds");
            if (stop) seeds.markers = {999904, true, {}};
            checked(original->build(read, seeds, reference->view(), config, *sw, expected));
            checked(reduced->build(read, seeds, reference->view(), config, *kw, actual));
            if (windows(expected) != windows(actual) ||
                expected.markers.normal_early_stop != actual.markers.normal_early_stop ||
                expected.generation.value != actual.generation.value)
                throw std::runtime_error("paired anchor projection changed window or marker");
            for (const auto& w : actual.windows)
                if (w.last_anchor) throw std::runtime_error("unexpected forced last anchor");
        };
        const auto a = clean.substr(0, 23);
        for (unsigned pos : {0u, 80u, 72u, 8u}) {
            const auto b = reverseComplement(clean.substr(pos, 27));
            testPair(a, b);
            testPair(b, a); // R2 comes first after projection.
        }
        testPair(a, clean.substr(8, 27)); // Opposite orientations.
        testPair(a, reverseComplement(border.substr(0, 27))); // Different chromosomes.
        testPair(a, reverseComplement(clean.substr(72, 27)), true);
        testPair(a, reverseComplement(clean.substr(72, 27)));
    };
    checkAnchors(standard);
    auto layout = standard;
    layout.winAnchorDistNbins = layout.winBinN; // Also exercise the non-precomputed flanks.
    checkAnchors(layout);
    layout = standard;
    layout.seedPerWindowNmax = 1;
    checkAnchors(layout);
    layout = standard;
    layout.alignWindowsPerReadNmax = 1;
    checkAnchors(layout);
    layout = standard;
    layout.winAnchorMultimapNmax = 0;
    checkAnchors(layout);
    for (const unsigned shift : {4u, 8u}) {
        const auto bins = (reference->starGenome().size() >> shift) + 1;
        WindowConfig layout{50, shift, 8 - shift, bins, 9, 4, 50, 10, 100, 0, 0};
        auto sw = checked(original->createWorkspace(layout, reference->view(), {}, {}));
        auto kw = checked(reduced->createWorkspace(layout, reference->view(), {}, {}));
        WindowBatch expected, actual;
        SeedBatch seeds;
        for (const auto& first : {clean, reversed, left})
        for (const auto& second : {clean, reversed, right, border}) {
            auto input = preparePairedFastq("@whole/1", first, std::string(first.size(), 'I'),
                "@whole/2", second, std::string(second.size(), 'I'), 0);
            const auto& read = input.mapping.view();
            checked(finder->find(read, *work, seeds));
            checked(original->build(read, seeds, reference->view(), layout, *sw, expected));
            checked(reduced->build(read, seeds, reference->view(), layout, *kw, actual));
            if (windows(expected) != windows(actual) || seeds.seeds.size() <= 2)
                throw std::runtime_error("paired windows or ordinary seed delivery changed");
            for (std::size_t i = 0; i < seeds.seeds.size(); ++i)
                if (seeds.seeds[i].occurrences.set.value != i)
                    throw std::runtime_error("ordinary paired delivery renumbered raw handles");
            const auto count = seeds.seeds.size();
            checked(finder->findForPairedWindows(read, *work, seeds, shift));
            checked(reduced->build(read, seeds, reference->view(), layout, *kw, actual));
            if (windows(expected) != windows(actual) || (shift == 4 && seeds.seeds.size() != count))
                throw std::runtime_error("paired seed shortcut changed windows or crossed a bin");
#if !defined(KRINON_LEGACY_SEED_SEARCH) && !defined(KRINON_KEEP_PAIRED_SEARCH)
            if (shift == 8 && first != left && second != right && seeds.seeds.size() != 2)
                throw std::runtime_error("unique ends did not reduce to one seed per mate");
#endif
            checked(finder->findForPairedWindows(read, *work, seeds, 4));
            if (seeds.seeds.size() != count)
                throw std::runtime_error("first mate reused across different window bin sizes");
            checked(finder->findForPairedWindows(read, *work, seeds, shift));
            checked(finder->find(read, *work, seeds));
            if (seeds.seeds.size() != count)
                throw std::runtime_error("reduced first mate leaked into ordinary find");
        }
    }

    // R2 length can change the effective start spacing even when R1 is
    // identical. Use a ratio that crosses the boundary between start counts.
    auto variable = search.config();
    variable.seedSearchStartLmaxOverLread = 0.15;
    KrinonSeedSearch spaced(index, reference, extension, variable);
    KrinonSeedSearch::FirstMateCache spaced_cache;
    SuffixSeedSearchResult previous;
    for (auto length : {151u, 40u, 40u, 255u}) {
        auto read = preparePairedFastq("@spacing/1", clean, std::string(clean.size(), 'I'),
            "@spacing/2", border.substr(0, length), std::string(length, 'I'), 0);
        SuffixSeedSearchResult fresh;
        checked(spaced.search(read.mapping.view(), fresh));
        checked(spaced.searchImpl(read.mapping.view(), previous, false, &spaced_cache));
        if (snapshot(previous) != snapshot(fresh))
            throw std::runtime_error("first mate reused across incompatible start spacing");
    }

    // Fail R2 after a reusable R1. The next search must start with clean state.
    auto limited = search.config();
    auto first_only = preparePairedFastq("@capacity/1", clean, std::string(clean.size(), 'I'),
        "@capacity/2", std::string(151, 'N'), std::string(151, 'I'), 0);
    auto both = preparePairedFastq("@capacity/1", clean, std::string(clean.size(), 'I'),
        "@capacity/2", right, std::string(right.size(), 'I'), 1);
    SuffixSeedSearchResult limited_result;
    checked(search.search(first_only.mapping.view(), limited_result));
    limited.seedPerReadNmax = limited_result.pieces.size();
    KrinonSeedSearch restricted(index, reference, extension, limited);
    KrinonSeedSearch::FirstMateCache limited_cache;
    checked(restricted.searchImpl(first_only.mapping.view(), limited_result, false, &limited_cache));
    const auto status = restricted.searchImpl(both.mapping.view(), limited_result, false, &limited_cache);
    if (!std::holds_alternative<Failure>(status) ||
        std::get<Failure>(status).kind != ErrorKind::Capacity || limited_cache.valid)
        throw std::runtime_error("R2 failure left a reusable first mate");
    checked(restricted.searchImpl(first_only.mapping.view(), limited_result, false, &limited_cache, 8));
    const auto reduced_status = restricted.searchImpl(both.mapping.view(), limited_result, false, &limited_cache, 8);
    if (!std::holds_alternative<Failure>(reduced_status) ||
        std::get<Failure>(reduced_status).kind != ErrorKind::Capacity || limited_cache.valid)
        throw std::runtime_error("reduced first mate failed to charge omitted seeds against capacity");

    // Keep R2 and the spacer fixed. A split alignment in R1 consumes
    // additional slots and R2 must still stop at the reduced capacity.
    checked(search.search(both.mapping.view(), limited_result));
    limited.seedPerReadNmax = limited_result.pieces.size();
    KrinonSeedSearch tight(index, reference, extension, limited);
    auto more = preparePairedFastq("@capacity/1", left.substr(0, 72) + right.substr(72),
        std::string(151, 'I'), "@capacity/2", right, std::string(151, 'I'), 2);
    checked(tight.searchImpl(both.mapping.view(), limited_result, false, &limited_cache, 8));
#ifndef KRINON_RECHECK_SECOND_MATE
    if (!limited_cache.valid || !limited_cache.ready[0] || limited_cache.second.size() != right.size())
        throw std::runtime_error("missing reusable R2 interval before capacity test");
#endif
    SuffixSeedSearchResult fresh;
    const auto cold = tight.searchImpl(more.mapping.view(), fresh, false, nullptr, 8);
    const auto warm = tight.searchImpl(more.mapping.view(), limited_result, false, &limited_cache, 8);
    if (!std::holds_alternative<Failure>(cold) || !std::holds_alternative<Failure>(warm) ||
        std::get<Failure>(cold).kind != ErrorKind::Capacity ||
        std::get<Failure>(warm).kind != ErrorKind::Capacity || limited_cache.valid ||
        fresh.pieces.empty() || fresh.pieces.back().fragment != 1 || snapshot(fresh) != snapshot(limited_result))
        throw std::runtime_error("reusing R2 changed capacity failure or retained partial state");

#if defined(__unix__) && !defined(KRINON_LEGACY_SEED_SEARCH)
    const auto* sparse_setting = std::getenv("KRINON_SPARSE_INDEX");
    if (!sparse_setting || std::string_view(sparse_setting) != "0") {
        auto query = clean;
        query[100] = query[100] == 'A' ? 'C' : 'A';
        auto single = prepareSingleFastq("@shift", query, std::string(query.size(), 'I'), 0);
        SuffixSeedSearchResult expected, actual;
        checked(search.searchImpl(single.mapping.view(), expected, true));

        // Only the newly constructed search sees the optional table.
        const auto& id = index->identity();
        const auto& sa = index->suffixArray();
        const auto header = SparseUniqueness::header(id.artifact_sha256, id.reference_semantic_id,
                                                    index->physicalLength(), sa.size());
        std::string bytes(SparseUniqueness::bytes(index->physicalLength()), char(255));
        for (std::size_t i = 0; i < sa.size(); ++i)
            if (!(sa[i] % SparseUniqueness::stride))
                bytes[sa[i] / SparseUniqueness::stride] =
                    char(std::max(extension->lcp()[i], extension->lcp()[i + 1]));
        Sha256 digest;
        digest.update(header);
        digest.update(bytes);
        std::ofstream(index->artifact().parent_path() / SparseUniqueness::filename, std::ios::binary)
            << header << bytes << digest.finish();
        KrinonSeedSearch shifted(index, reference, extension, search.config());
        checked(shifted.searchImpl(single.mapping.view(), actual, true));
        if (std::none_of(actual.pieces.begin(), actual.pieces.end(),
                         [](const auto& p) { return p.sa_shift == 37 && p.length == 63; }) ||
            snapshot(expected, true) != snapshot(actual, true) ||
            !test::sameSeeds(expected, actual, *index, *reference))
            throw std::runtime_error("missing or incorrect shifted window seed");

        KrinonSeedSearch::FirstMateCache replay;
        SuffixSeedSearchResult cached;
        const auto compare = [&](const std::string& a, const std::string& b) {
            auto pair = preparePairedFastq("@shift/1", a, std::string(a.size(), 'I'),
                "@shift/2", b, std::string(b.size(), 'I'), 0);
            checked(shifted.searchImpl(pair.mapping.view(), actual, false, nullptr, 8));
            checked(shifted.searchImpl(pair.mapping.view(), cached, false, &replay, 8));
            if (snapshot(actual) != snapshot(cached))
                throw std::runtime_error("mate replay changed shifted seed intervals");
        };
        const auto second = reverseComplement(query);
        compare(query, right);
        compare(query, second); // Replay the shifted first mate.
        compare(left, second);  // Reuse the second mate's original intervals.
    }
#endif
}

void checkLcpLimit(const std::filesystem::path& directory) {
    const auto fasta = directory / "repeat.fa";
    { std::ofstream out(fasta); out << ">repeat\n" << std::string(10030, 'A') << '\n'; }
    GenomeReferenceService references;
    auto built = checked(references.buildBase(ReferenceBuildRequest{{fasta}, directory / "repeat",
        BackendOptions{"krinon-reference-v1", 1,
            {OptionProvenance{"genomeChrBinNbits", {}, {"8"}, "test"}}}}));
    auto reference = std::static_pointer_cast<const GenomeReferenceData>(built.lease);
    SuffixArrayIndexBackend backend;
    auto index = std::static_pointer_cast<const SuffixArrayIndex>(checked(backend.build(
        {"krinon-sa", directory / "repeat/index.sa", BackendOptions{"krinon-sa-v3", 3,
            {OptionProvenance{"genomeSAindexNbases", {}, {"4"}, "test"}}}}, reference)));
    KrinonExtensionBackend extensions({4, 16});
    auto extension = std::static_pointer_cast<const KrinonSearchExtension>(checked(
        extensions.build({}, index, reference)));
    const SeedConfig config{0, 0, 1.0, 10000, 1000, 1, 1, 10, 0};
    KrinonSeedSearch search(index, reference, extension, config);
    const auto path = directory / "repeat.ext";
    checked(extensions.save(*extension, path));
    auto compact = std::static_pointer_cast<const KrinonSearchExtension>(checked(extensions.loadCompact(path)));
    KrinonSeedSearch compact_search(index, reference, compact, config);
    StarSeedSearch baseline(index, reference, config);
    for (const auto length : {2u, 4u, 29u, 30u, 31u, 32u, 254u, 255u}) {
        for (const bool mismatch : {false, true}) {
            auto query = std::string(length, 'A');
            if (mismatch) query += 'C';
            auto read = prepareSingleFastq("@limit", query, std::string(query.size(), 'I'), length);
            SuffixSeedSearchResult result;
            const auto actual_status = search.search(read.mapping.view(), result);
            SuffixSeedSearchResult compact_result;
            const auto compact_status = compact_search.search(read.mapping.view(), compact_result);
            if (compact_status.index() != actual_status.index() || snapshot(result) != snapshot(compact_result))
                throw std::runtime_error("compact samples changed LCP threshold behavior");
            SuffixSeedSearchResult expected;
            const auto expected_status = baseline.search(read.mapping.view(), expected);
            if (actual_status.index() != expected_status.index())
                throw std::runtime_error("LCP threshold status differs");
            if (std::holds_alternative<Failure>(expected_status)) {
                if (std::get<Failure>(expected_status).kind != std::get<Failure>(actual_status).kind)
                    throw std::runtime_error("LCP threshold failure kind differs");
                continue;
            }
            const auto count = 10031 - length;
            if (count > config.seedMultimapNmax) {
                if (!result.pieces.empty() || result.map_marker != expected.map_marker ||
                    result.counters.min_multimaps <= config.seedMultimapNmax ||
                    result.counters.min_multimaps > count)
                    throw std::runtime_error("LCP overflow did not retain a rejected count lower bound");
                expected.counters.min_multimaps = result.counters.min_multimaps;
            } else {
                if (result.pieces.size() != 1 || result.pieces.front().length != length ||
                    result.pieces.front().multiplicity != count || result.map_marker != 0)
                    throw std::runtime_error("LCP scan truncated an accepted interval");
                const auto& piece = result.pieces.front();
                if (piece.sa_end - piece.sa_begin + 1 != count)
                    throw std::runtime_error("LCP interval cardinality differs");
            }
            if (snapshot(expected) != snapshot(result))
                throw std::runtime_error("LCP threshold differs from STAR retained delivery");
        }
    }
    // A long accepted match can have rejected shorter reused prefixes.
    auto reuse_config = config;
    reuse_config.seedSearchStartLmax = 10;
    KrinonSeedSearch reuse(index, reference, extension, reuse_config);
    StarSeedSearch reuse_baseline(index, reference, reuse_config);
    auto input = prepareSingleFastq("@repeat-prefix", std::string(100, 'A'), std::string(100, 'I'), 0);
    SuffixSeedSearchResult actual, expected;
    checked(reuse.search(input.mapping.view(), actual));
    checked(reuse_baseline.search(input.mapping.view(), expected));
    // All retained seeds here are multi-hits. Compare direction and SA ranks
    // directly because sorting projected coordinates hides reflected intervals.
    if (snapshot(actual) != snapshot(expected))
        throw std::runtime_error("repeat prefix cutoff changed retained seeds or hit order");
    std::size_t rejected = 0;
    for (const auto& table : actual.prefixes) {
        for (const auto& prefix : table) {
            if (prefix.length && 10031 - prefix.length > config.seedMultimapNmax) {
                ++rejected;
                if (prefix.end - prefix.begin != config.seedMultimapNmax + 1)
                    throw std::runtime_error("repeat prefix expansion continued past cutoff");
            }
        }
    }
    if (rejected == 0) throw std::runtime_error("repeat prefix cutoff was not exercised");

    // A stride of 9 leaves a 31-base tail at start 4, exactly 10,000 hits.
    auto pair = preparePairedFastq("@repeat/1", std::string(67, 'A'), std::string(67, 'I'),
        "@repeat/2", std::string(67, 'T'), std::string(67, 'I'), 0);
    checked(reuse.search(pair.mapping.view(), actual));
    checked(reuse_baseline.search(pair.mapping.view(), expected));
    if (snapshot(actual) != snapshot(expected))
        throw std::runtime_error("paired prefix reuse changed STAR hit order at the cutoff");
}

}

std::string windows(const WindowBatch& batch) {
    std::ostringstream s;
    s << batch.markers.legacy_map_marker;
    for (const auto& w : batch.windows) {
        s << ':' << w.id.value << ',' << w.chromosome.value << ',' << int(w.orientation)
          << ',' << w.first_bin.value << ',' << w.last_bin_inclusive.value << ',' << w.alive
          << ',' << w.minimum_recordable_length;
        for (const auto& seed : w.seeds)
            s << ';' << seed.read_start.value << ',' << seed.genome_start.value << ',' << seed.length
              << ',' << seed.repeat_count << ',' << seed.anchor << ',' << int(seed.mate) << ',' << seed.sjdb.encoded();
    }
    return s.str();
}
int main(int argc, char** argv) {
    if (argc < 3 || argc > 5) return 2;
    const bool seeds_only = argc == 5 && std::string_view(argv[4]) == "--seeds-only";
    auto directory = std::filesystem::temp_directory_path() /
        ("krinon-alternative-test-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        checkDirectory();
        SeedBlockRegions regions;
        for (auto strand : {Orientation::Forward, Orientation::Reverse}) {
            for (unsigned i = strand == Orientation::Forward ? 0 : 5; i < 256; i += 11) {
                const auto start = 128 * i + 125;
                regions.mark(start, start + 7, 16, strand);
                for (unsigned j = 0; j <= 7; ++j)
                    if (!regions.possible(std::uint64_t(start + j) << 16, strand))
                        throw std::runtime_error("occupied region excluded at a bin boundary");
            }
        }
        GenomeReferenceService references;
        auto ready = checked(references.buildBase(ReferenceBuildRequest{
            {std::filesystem::path(argv[1])}, directory,
            BackendOptions{"krinon-reference-v1", 1,
                {OptionProvenance{"genomeChrBinNbits", {}, {"8"}, "test"}}}}));
        AnnotationConfig annotation{};
        annotation.sjdbGTFfile = std::filesystem::path(argv[2]);
        annotation.sjdbGTFfeatureExon = "exon";
        annotation.sjdbGTFtagExonParentTranscript = "transcript_id";
        annotation.sjdbGTFtagExonParentGene = "gene_id";
        annotation.sjdbOverhang = 16;
        annotation.limitSjdbInsertNsj = 100;
        ready = checked(references.applyAnnotations(
            ready.lease, ReferenceAnnotationRequest{annotation, directory}));
        auto reference = std::dynamic_pointer_cast<const GenomeReferenceData>(ready.lease);
        SuffixArrayIndexBackend backend;
        SearchIndexRequest request{"krinon-sa", directory/"index.sa",
            BackendOptions{"krinon-sa-v3", 3,
                {OptionProvenance{"genomeSAindexNbases", {}, {"4"}, "test"}}}};
        auto index = std::dynamic_pointer_cast<const SuffixArrayIndex>(
            checked(backend.build(request, reference)));
        if (!index || reference->junctions().empty())
            throw std::runtime_error("test index is incomplete");

        checked(backend.save(*index, request.artifact));
        SuffixArrayIndexBackend native_backend({}, false);
        auto native_index = std::static_pointer_cast<const SuffixArrayIndex>(
            checked(native_backend.load(request, reference)));
        if (!native_index->prefixIndex().bytes().empty())
            throw std::runtime_error("Krinon-only load retained STAR SAi");

        const auto k = argc >= 4 ? static_cast<unsigned>(std::stoul(argv[3])) : 4;
        KrinonExtensionBackend extensions({k, k == 3 ? 16u : 4u});
        IndexExtensionRequest extension_request{std::string(krinon_search_extension_id), directory / "search.ext", {}};
        auto extension = checked(extensions.build(extension_request, native_index, reference));
        const auto& built_extension = static_cast<const KrinonSearchExtension&>(*extension);
        for (std::uint64_t code = 0; code < (1ULL << (2 * k)); ++code) {
            unsigned best = 0;
            std::uint64_t first_rank = 0, rank = 0;
            for (auto physical : native_index->suffixArray()) {
                const auto suffix = suffixText(*reference, physical);
                unsigned length = 0;
                while (length < k && suffix[length] == ((code >> (2*(k-length-1))) & 3)) ++length;
                if (length > best) { best = length; first_rank = rank; }
                if (best == k) break;
                ++rank;
            }
            if (built_extension.presentPrefix(code) != best)
                throw std::runtime_error("native directory prefix differs from exhaustive SA search");
            if (best && built_extension.entry(code).begin != first_rank)
                throw std::runtime_error("native prefix start differs from exhaustive SA search, code=" +
                    std::to_string(code) + " expected=" + std::to_string(first_rank) +
                    " actual=" + std::to_string(built_extension.entry(code).begin));
        }
        checkUpgrade(extensions, extension_request, index, reference,
            static_cast<const KrinonSearchExtension&>(*extension));
        checked(extensions.save(*extension, extension_request.artifact));
        auto compact = std::static_pointer_cast<const KrinonSearchExtension>(
            checked(extensions.loadCompact(extension_request.artifact)));
        if ((compact->shortSamples() != nullptr) != (built_extension.config().samples_per_bucket == 16))
            throw std::runtime_error("unexpected compact sample layout");
        if (compact->shortSamples()) {
            if (!std::holds_alternative<Failure>(extensions.save(*compact, extension_request.artifact)))
                throw std::runtime_error("compact view must not replace the original extension");
            for (std::uint64_t code = 0; code < (1ULL << (2 * k)); ++code)
                for (unsigned i = 0; i < 16; ++i)
                    if (compact->shortSamples()[code].keys[i] !=
                        (built_extension.sample(code, i) >> (32 - KrinonShortSamples::bits)))
                        throw std::runtime_error("compact sample prefix differs from dense key");
        }
        auto loaded = checkStorage(extensions, extension_request, index, reference, std::move(extension));
        auto bundle = checked(bindIndexExtensions(native_index, reference, std::span(&loaded, 1)));
        SeedConfig config{50, 0, 1.0, 10000, 1000, 1, 1, 10, 0};
        StarSeedSearch baseline(index, reference, config);
        KrinonSeedSearch compact_search(native_index, reference, compact, config);
        KrinonSeedSearch alternative(native_index, reference,
            std::static_pointer_cast<const KrinonSearchExtension>(loaded), config);
        auto empty_index = std::make_shared<SuffixArrayIndex>(index->identity(), reference,
            request.artifact, std::string(index->algorithmId()), index->prefixBases(),
            index->suffixLengthMax(), index->physicalLength(), PackedSuffixArray::zeroed(0, 1),
            std::vector<PrefixRange>{}, StarPrefixIndex{}, false);
        auto empty_config = config;
        empty_config.outFilterMatchNmin = 10;
        KrinonSeedSearch empty_search(empty_index, reference,
            std::static_pointer_cast<const KrinonSearchExtension>(loaded), empty_config);
        for (const auto& [query, marker] : std::array<std::pair<std::string, std::uint64_t>, 4>{{
            {"ACGTACGTACGT", 999901}, {"ACGT", 999910}, {"NNNNNNNNNNNN", 999904}, {"", 0}}}) {
            auto input = prepareSingleFastq("@empty", query, std::string(query.size(), 'I'), 0);
            SuffixSeedSearchResult result;
            checked(empty_search.search(input.mapping.view(), result));
            if (result.map_marker != marker || !result.pieces.empty())
                throw std::runtime_error("empty SA changed seed mapping status");
        }
        auto plan = std::make_shared<SeedSearchPlan>(SeedSearchPlan{
            {SeedContract::Star2711bEquivalent, HitOrder::Star2711b, true, true, true, 1,
             std::string(star_seed_search_domain)}, {}, config, {}});
        checkShiftedDelivery(native_index, reference, plan);
        auto finder = checked(makeKrinonSeedFinder(bundle, plan));
        auto work = checked(finder->createWorkspace({}, {}));
        if (finder->outputContract().hit_order != HitOrder::BackendNative ||
            plan->delivery.hit_order != HitOrder::Star2711b)
            throw std::runtime_error("native finder changed the shared STAR plan");

        auto star_window = checked(makeStarWindowBuilder(reference));
        auto krinon_window = checked(makeKrinonWindowBuilder(reference));
        const auto bins = reference->starGenome().size() / 16 + 1;
        const WindowConfig window_config{50, 4, 4, bins, 9, 4, 50, 10, 10000, 0, 0};
        checked(star_window->validateSeedContract(finder->outputContract(), window_config));
        checked(krinon_window->validateSeedContract(finder->outputContract(), window_config));
        auto star_work = checked(star_window->createWorkspace(window_config, reference->view(), {}, {}));
        auto krinon_work = checked(krinon_window->createWorkspace(window_config, reference->view(), {}, {}));
        WindowBatch a_windows, b_windows;
        SuffixSeedSearchResult a, b;
        SeedBatch seeds;
        std::uint64_t tested = 0, skipped = 0;
        const auto test = [&](const MappingRead& read, const std::string& query) {
            auto status = baseline.search(read, a);
            // Check the legacy searcher's handling of a zero-length maximal mappable prefix.
            if (std::holds_alternative<Failure>(status)) { ++skipped; return; }
            checked(alternative.search(read, b));
            if (compact->shortSamples()) {
                SuffixSeedSearchResult compact_result;
                checked(compact_search.search(read, compact_result));
                if (snapshot(compact_result) != snapshot(b))
                    throw std::runtime_error("compact sample search differs for " + query);
            }
            if (snapshot(a, true) != snapshot(b, true) || !test::sameSeeds(a, b, *index, *reference))
                throw std::runtime_error("seed difference query=" + query + "\nSTAR=" + snapshot(a) + "\nKrinon=" + snapshot(b));
            checked(finder->find(read, *work, seeds));
            checked(star_window->build(read, seeds, reference->view(), window_config, *star_work, a_windows));
            if (!seeds_only) {
            checked(krinon_window->build(read, seeds, reference->view(), window_config, *krinon_work, b_windows));
            if (windows(a_windows) != windows(b_windows))
                throw std::runtime_error("window difference query=" + query + "\nSTAR=" + windows(a_windows) + "\nKrinon=" + windows(b_windows));
            }
            ++tested;
        };
        // Test canonical suffixes ending at N or padding in all four physical segments, including
        // reverse SJ text. Extend the query past the separator to force a boundary comparison.
        for (const auto physical : native_index->suffixArray()) {
            const auto suffix = suffixText(*reference, physical);
            std::string query;
            while (query.size() < 32 && suffix[query.size()] < 4)
                query += "ACGT"[suffix[query.size()]];
            if (query.empty() || query.size() == 32) continue;
            query += "ACGT";
            auto read = prepareSingleFastq("@boundary", query, std::string(query.size(), 'I'), tested);
            test(read.mapping.view(), query);
        }
        for (unsigned length = 1; length <= 6; ++length) {
            for (unsigned code = 0; code < (1u << (2 * length)); ++code) {
                std::string query(length, 'A');
                for (unsigned i = 0; i < length; ++i) query[i] = "ACGT"[(code >> (2 * i)) & 3];
                auto read = prepareSingleFastq("@test", query, std::string(length, 'I'), tested);
                test(read.mapping.view(), query);
            }
        }
        std::mt19937 random(71211);
        std::string sequence;
        for (const auto base : reference->starGenome()) sequence += "ACGTNN"[static_cast<unsigned>(base)];
        for (unsigned i = 0; i < 4000; ++i) {
            const auto length = 12 + random() % 243;
            const auto start = random() % (sequence.size() - length);
            std::string query = sequence.substr(start, length);
            if (i % 2) query[random() % length] = "ACGTN"[random() % 5];
            auto read = prepareSingleFastq("@random", query, std::string(length, 'I'), tested);
            test(read.mapping.view(), query);
            if (i % 4 == 0) {
                auto paired = preparePairedFastq("@pair/1", query, std::string(length, 'I'),
                    "@pair/2", sequence.substr(start + 1, length), std::string(length, 'I'), tested);
                test(paired.mapping.view(), query + "/paired");
            }
        }
        // Short single reads change the effective start spacing; a split
        // exactly equal to that spacing has only the initial start.
        for (const auto length : {38u, 44u, 49u, 50u, 51u, 100u, 150u}) {
            const auto query = sequence.substr(20, length);
            auto single = prepareSingleFastq("@start-boundary", query, std::string(length, 'I'), tested);
            auto pair = preparePairedFastq("@start-boundary/1", query, std::string(length, 'I'),
                "@start-boundary/2", query, std::string(length, 'I'), tested);
            test(single.mapping.view(), query);
            test(pair.mapping.view(), query + "/paired");
        }
        for (const auto capacity : {1u, 2u, 5u}) {
            auto limited = config;
            limited.seedPerReadNmax = capacity;
            StarSeedSearch expected(index, reference, limited);
            KrinonSeedSearch actual(native_index, reference,
                std::static_pointer_cast<const KrinonSearchExtension>(loaded), limited);
            for (unsigned trial = 0; trial < 100; ++trial) {
                const auto query = sequence.substr(20 + trial, 151);
                auto input = prepareSingleFastq("@capacity", query, std::string(query.size(), 'I'), trial);
                SuffixSeedSearchResult wanted, got;
                const auto a_status = expected.search(input.mapping.view(), wanted);
                const auto b_status = actual.search(input.mapping.view(), got);
                if (a_status.index() != b_status.index() ||
                    (std::holds_alternative<Failure>(a_status) &&
                     std::get<Failure>(a_status).kind != std::get<Failure>(b_status).kind) ||
                    snapshot(wanted, true) != snapshot(got, true) ||
                    !test::sameSeeds(wanted, got, *index, *reference))
                    throw std::runtime_error("seed capacity changed status/order/counters");
            }
        }
        auto reuse_config = config;
        reuse_config.seedSearchStartLmax = 7;
        reuse_config.seedSearchLmax = 17;
        StarSeedSearch reuse_baseline(index, reference, reuse_config);
        KrinonSeedSearch reuse_search(native_index, reference,
            std::static_pointer_cast<const KrinonSearchExtension>(loaded), reuse_config);
        SuffixSeedSearchResult reuse_a, reuse_b;
        for (unsigned trial = 0; trial < 200; ++trial) {
            std::string query(20 + (trial * 37) % 200, 'A');
            for (unsigned i = 0; i < query.size(); ++i) query[i] = "ACGT"[i % 4];
            if (trial % 2) query[query.size() / 2] = 'T';
            auto read = prepareSingleFastq("@reuse", query, std::string(query.size(), 'I'), trial);
            checked(reuse_baseline.search(read.mapping.view(), reuse_a));
            checked(reuse_search.search(read.mapping.view(), reuse_b));
            if (snapshot(reuse_a, true) != snapshot(reuse_b, true) || !test::sameSeeds(reuse_a, reuse_b, *index, *reference))
                throw std::runtime_error("query/prefix reuse changed seed order, counters or intervals");
        }
        // Exercise reuse at later starts and in reverse coordinates. Uncapped searches cover
        // mates, N and SJ boundaries. Capped comparisons use canonical single reads because
        // reverse cap scheduling can cross a split and diverge from STAR.
        for (const auto starts : {1u, 7u, 50u}) {
            for (const auto cap : {0u, 17u, 37u}) {
                auto covered_config = config;
                covered_config.seedSearchStartLmax = starts;
                covered_config.seedSearchLmax = cap;
                StarSeedSearch expected(index, reference, covered_config);
                KrinonSeedSearch actual(native_index, reference,
                    std::static_pointer_cast<const KrinonSearchExtension>(loaded), covered_config);
                SuffixSeedSearchResult expected_result, actual_result;
                for (unsigned trial = 0; trial < 240; ++trial) {
                    const auto size = 12 + random() % 243;
                    const auto offset = random() % (sequence.size() - size);
                    auto query = sequence.substr(offset, size);
                    if (trial % 3 == 1) query[size / 2] = "ACGT"[random() % 4];
                    if (trial % 3 == 2) query[size / 3] = 'N';
                    if (cap) {
                        for (auto& base : query) if (base == 'N') base = "ACGT"[random() % 4];
                    }
                    auto single = prepareSingleFastq("@covered", query, std::string(size, 'I'), trial);
                    auto pair = preparePairedFastq("@covered/1", query, std::string(size, 'I'),
                        "@covered/2", sequence.substr(offset + 1, size), std::string(size, 'I'), trial);
                    const std::array views{single.mapping.view(), pair.mapping.view()};
                    for (const auto read : std::span(views).first(cap ? 1 : 2)) {
                        const auto expected_status = expected.search(read, expected_result);
                        if (std::holds_alternative<Failure>(expected_status)) continue;
                        checked(actual.search(read, actual_result));
                        if (snapshot(expected_result, true) != snapshot(actual_result, true) || !test::sameSeeds(expected_result, actual_result, *index, *reference))
                            throw std::runtime_error("covered/prefix reuse differs: starts=" +
                                std::to_string(starts) + " cap=" + std::to_string(cap) +
                                " query=" + query + "\nSTAR=" + snapshot(expected_result) +
                                "\nKrinon=" + snapshot(actual_result));
                    }
                }
            }
        }
        checkLcpLimit(directory);
        checkUniqueEnds(directory);
        std::filesystem::remove_all(directory);
        std::cout << tested << (seeds_only ? " seed queries agree; " : " seed/window queries agree; ") << skipped << " queries rejected by baseline; extension round trip passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\nartifacts: " << directory << '\n';
        return 1;
    }
}
