#include "../../runtime/reference_service.hpp"
#include "equivalence.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../seed_search/krinon_search.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../window/star_window.hpp"
#include "../../window/krinon_window.hpp"
#include "../../window/krinon_native_window.hpp"
#include "../../common/binary.hpp"
#include "../../index/suffix_text.hpp"
#include <chrono>
#include <cerrno>
#include <cstdlib>
#include <limits>
#if defined(KRINON_TEST_WRAP_MADVISE)
#include <sys/mman.h>
#include <unistd.h>
namespace {
bool advice_scope=false;
int advice_error=0;
unsigned advice_calls=0;
bool advice_aligned=true;
}
extern "C" int __real_madvise(void*,std::size_t,int);
extern "C" int __wrap_madvise(void* address,std::size_t length,int advice) {
    if (!advice_scope || advice!=MADV_HUGEPAGE) return __real_madvise(address,length,advice);
    ++advice_calls;
    const auto page=static_cast<std::uintptr_t>(::sysconf(_SC_PAGESIZE));
    advice_aligned=advice_aligned && page!=0 &&
        reinterpret_cast<std::uintptr_t>(address)%page==0 && length!=0 && length%page==0;
    if (advice_error) { errno=advice_error; return -1; }
    return 0; // Simulated success is not evidence of actual huge-page coverage.
}
#endif
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
using namespace krinon::star2711b;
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
            << ',' << p.sa_begin << ',' << p.sa_end << ',' << p.fragment;
    return out.str();
}

void checkAdviceRange() {
    for (std::uintptr_t page=1;page<=9;++page)
        for (std::uintptr_t begin=0;begin<=31;++begin)
            for (std::uint64_t bytes=0;bytes<=40;++bytes) {
                std::size_t first=0,length=0;
                // Independent enumeration of full pages, without rounding formulas.
                for (std::uintptr_t candidate=0;candidate<80;candidate+=page)
                    if (candidate>=begin && candidate+page<=begin+bytes) {
                        if (length==0) first=candidate-begin;
                        length+=page;
                    }
                const auto actual=detail::genomeAdviceRange(begin,bytes,page);
                if (actual!=std::pair<std::size_t,std::size_t>{first,length})
                    throw std::runtime_error("genome advice range differs from full-page enumeration");
                if (length && ((begin+actual.first)%page || actual.second%page ||
                    actual.first+actual.second>bytes))
                    throw std::runtime_error("genome advice escapes allocation");
            }
    const auto maximum=std::numeric_limits<std::uintptr_t>::max();
    for (const auto range : {detail::genomeAdviceRange(0,10,0),
            detail::genomeAdviceRange(maximum,1,1),
            detail::genomeAdviceRange(maximum-3,4,1),
            detail::genomeAdviceRange(1,std::numeric_limits<std::uint64_t>::max(),1)})
        if (range.second) throw std::runtime_error("invalid genome advice range accepted");
    if (detail::genomeAdviceRange(maximum-3,3,1)!=
        std::pair<std::size_t,std::size_t>{0,3})
        throw std::runtime_error("valid maximal genome advice endpoint rejected");
}

#if defined(KRINON_TEST_WRAP_MADVISE)
struct AdviceScope {
    bool had_value;
    std::string previous;
    AdviceScope(const char* value,int error) {
        const auto* old=std::getenv("KRINON_INDEX_ANON_HUGE");
        had_value=old!=nullptr; if (old) previous=old;
        if (value) ::setenv("KRINON_INDEX_ANON_HUGE",value,1);
        else ::unsetenv("KRINON_INDEX_ANON_HUGE");
        advice_error=error; advice_calls=0; advice_aligned=true; advice_scope=true;
    }
    ~AdviceScope() {
        advice_scope=false;
        if (had_value) ::setenv("KRINON_INDEX_ANON_HUGE",previous.c_str(),1);
        else ::unsetenv("KRINON_INDEX_ANON_HUGE");
    }
};
void checkGenomeAdvice(std::shared_ptr<const SuffixArrayIndex> index,
    std::shared_ptr<const GenomeReferenceData> reference,
    std::shared_ptr<const KrinonSearchExtension> extension,SeedConfig config) {
    const auto page=::sysconf(_SC_PAGESIZE);
    if (page<=0 || index->physicalLength()<2*static_cast<std::uint64_t>(page))
        throw std::runtime_error("genome advice fixture has no guaranteed complete page");
    config.seedMultimapNmax=20000; // Keep this fixture's repeated intervals fully accepted.
    StarSeedSearch baseline(index,reference,config);
    for (const auto* setting : {static_cast<const char*>(nullptr),"","0","true","01","1"})
        for (const auto error : {0,ENOMEM,EINVAL}) {
            AdviceScope scope(setting,error);
            KrinonSeedSearch search(index,reference,extension,config);
            const bool enabled=setting && std::string_view(setting)=="1";
            if (advice_calls!=(enabled ? 1u : 0u) || !advice_aligned)
                throw std::runtime_error("genome advice enable/range/call count differs");
            struct Case {
                const char* name;
                std::string query;
                bool index_failure;
                bool two_splits;
            };
            const std::array<Case,7> cases{{
                {"A30",std::string(30,'A'),false,false},
                {"A254",std::string(254,'A'),false,false},
                {"T40",std::string(40,'T'),false,false},
                {"A40T30",std::string(40,'A')+std::string(30,'T'),false,false},
                {"N-splits","NN"+std::string(40,'A')+"NN"+std::string(30,'T')+"N",false,true},
                {"absent-C",std::string(40,'A')+"C",true,false},
                {"absent-CG","NNACGTACGT",true,false}
            }};
            for (const auto& test : cases) {
                auto input=prepareSingleFastq("@genome-advice",test.query,
                    std::string(test.query.size(),'I'),0);
                SuffixSeedSearchResult actual,expected;
                // Always execute both independent backends before checking either status.
                const auto actual_status=search.search(input.mapping.view(),actual);
                const auto expected_status=baseline.search(input.mapping.view(),expected);
                const auto* actual_failure=std::get_if<Failure>(&actual_status);
                const auto* expected_failure=std::get_if<Failure>(&expected_status);
                const auto context=std::string("genome advice case=")+test.name+
                    " setting="+(setting ? setting : "<unset>")+" errno="+std::to_string(error);
                if (test.index_failure) {
                    if (!actual_failure || !expected_failure ||
                        actual_failure->kind!=ErrorKind::Index || actual_failure->stage!=Stage::Seed ||
                        expected_failure->kind!=ErrorKind::Index || expected_failure->stage!=Stage::Seed)
                        throw std::runtime_error(context+": expected both Index/Seed failures");
                } else {
                    if (actual_failure || expected_failure)
                        throw std::runtime_error(context+": expected both successful searches");
                    if (actual.pieces.empty() || expected.pieces.empty() ||
                        (test.two_splits && (actual.splits.size()!=2 || expected.splits.size()!=2)) ||
                        snapshot(actual,true)!=snapshot(expected,true) ||
                        snapshot(actual)!=snapshot(expected) ||
                        !test::sameSeeds(actual,expected,*index,*reference))
                        throw std::runtime_error(context+": nonempty STAR seed oracle result differs");
                }
            }
        }
}
#endif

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

    // Cut metadata, each packed payload and the LCP tail. None may produce a
    // view whose accessor can reach beyond the mapped file.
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
    KrinonExtensionBackend extensions({4, 4});
    auto extension = std::static_pointer_cast<const KrinonSearchExtension>(checked(
        extensions.build({}, index, reference)));
    const SeedConfig config{0, 0, 1.0, 10000, 1000, 1, 1, 10, 0};
#if defined(KRINON_TEST_WRAP_MADVISE)
    checkGenomeAdvice(index,reference,extension,config);
#endif
    KrinonSeedSearch search(index, reference, extension, config);
    StarSeedSearch baseline(index, reference, config);
    for (const auto length : {2u, 4u, 29u, 30u, 31u, 32u, 254u}) {
        for (const bool mismatch : {false, true}) {
            auto query = std::string(length, 'A');
            if (mismatch) query += 'C';
            auto read = prepareSingleFastq("@limit", query, std::string(query.size(), 'I'), length);
            SuffixSeedSearchResult result;
            const auto actual_status = search.search(read.mapping.view(), result);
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
    if (snapshot(actual, true) != snapshot(expected, true) ||
        !test::sameSeeds(actual, expected, *index, *reference))
        throw std::runtime_error("repeat prefix cutoff changed retained seeds");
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
}

}

std::string windows(const WindowBatch& batch) {
    std::ostringstream s;
    s << batch.generation.value << ":" << batch.markers.normal_early_stop << ":" << batch.markers.legacy_map_marker;
    for (const auto& w : batch.windows) {
        s << ':' << w.id.value << ',' << w.chromosome.value << ',' << int(w.orientation)
          << ',' << w.first_bin.value << ',' << w.last_bin_inclusive.value << ',' << w.alive
          << ',' << w.minimum_recordable_length << ',' << w.last_anchor.value_or(UINT64_MAX);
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
        checkAdviceRange();
        checkDirectory();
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
        KrinonExtensionBackend extensions({k, 4});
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
        auto loaded = checkStorage(extensions, extension_request, index, reference, std::move(extension));
        auto bundle = checked(bindIndexExtensions(native_index, reference, std::span(&loaded, 1)));
        SeedConfig config{50, 0, 1.0, 10000, 1000, 1, 1, 10, 0};
        StarSeedSearch baseline(index, reference, config);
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
        std::array<std::shared_ptr<const IWindowBuilder>, 2> native_windows{
            checked(makeKrinonNativeWindowBuilder(reference, false)), checked(makeKrinonNativeWindowBuilder(reference, true))};
        std::array<std::unique_ptr<StageWorkspace>, 2> native_work;
        std::array<WindowBatch, 2> native_out;
        for (unsigned mode = 0; mode < 2; ++mode)
            native_work[mode] = checked(native_windows[mode]->createWorkspace(window_config, reference->view(), {}, {}));
        WindowBatch a_windows, b_windows;
        SuffixSeedSearchResult a, b;
        SeedBatch seeds;
        std::uint64_t tested = 0, skipped = 0;
        const auto test = [&](const MappingRead& read, const std::string& query) {
            auto status = baseline.search(read, a);
            // Degenerate zero-length MMP is rejected by the old backend.
            if (std::holds_alternative<Failure>(status)) { ++skipped; return; }
            checked(alternative.search(read, b));
            if (snapshot(a, true) != snapshot(b, true) || !test::sameSeeds(a, b, *index, *reference))
                throw std::runtime_error("seed difference query=" + query + "\nSTAR=" + snapshot(a) + "\nKrinon=" + snapshot(b));
            checked(finder->find(read, *work, seeds));
            checked(star_window->build(read, seeds, reference->view(), window_config, *star_work, a_windows));
            if (!seeds_only) {
            checked(krinon_window->build(read, seeds, reference->view(), window_config, *krinon_work, b_windows));
            for (unsigned mode = 0; mode < 2; ++mode) {
                checked(native_windows[mode]->build(read, seeds, reference->view(), window_config, *native_work[mode], native_out[mode]));
                if (windows(native_out[mode]) != windows(b_windows))
                    throw std::runtime_error("native window differs from legacy query=" + query);
            }
            if (windows(a_windows) != windows(b_windows))
                throw std::runtime_error("window difference query=" + query + "\nSTAR=" + windows(a_windows) + "\nKrinon=" + windows(b_windows));
            }
            ++tested;
        };
        // Probe canonical suffixes ending at N/padding in all four physical
        // segments, including reverse SJ text. Appending bases forces the
        // comparison to reach the separator instead of ending with the query.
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
        // Exercise coverage reused at later starts and in reverse coordinates.
        // Default uncapped searches include mates, N and SJ boundaries. Capped
        // searches use canonical single reads: the pre-existing reverse cap
        // scheduling can cross a split and does not agree with STAR there.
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
        std::filesystem::remove_all(directory);
        std::cout << tested << (seeds_only ? " seed queries agree; " : " seed/window queries agree; ") << skipped << " queries rejected by baseline; extension round trip passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\nartifacts: " << directory << '\n';
        return 1;
    }
}
