// Compile the implementation in this test TU to observe only internal solve(),
// excluding the explicitly out-of-scope CandidateSet/SAM output allocation.
#include "../../stitching/krinon_stitch.cpp"
#include "../../reads/fastq_prepare.hpp"
#include <new>
#include <stdexcept>

namespace { thread_local bool counting = false; thread_local std::size_t allocations = 0; }
void* operator new(std::size_t size) {
    if (counting) ++allocations;
    if (auto* p = std::malloc(size ? size : 1)) return p;
    throw std::bad_alloc{};
}
void* operator new[](std::size_t size) { return ::operator new(size); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }

using namespace krinon::star2711b;
using namespace krinon::star2711b::krinon_stitch;

void checkFinishedMetadata(const FinishedPath& actual, const FinishedPath& expected) {
    if (actual.blocks != expected.blocks || actual.counts != expected.counts || actual.score != expected.score ||
        actual.mapped != expected.mapped || actual.genome_length != expected.genome_length ||
        actual.motif_counts != expected.motif_counts || actual.motif_strand != expected.motif_strand ||
        actual.mate != expected.mate || actual.spliced != expected.spliced)
        throw std::runtime_error("reused finish metadata differs from fresh result");
    // Only the unpacked active prefix is part of a completed path's value.
    for (unsigned i = 0; i < actual.blocks; ++i)
        if (actual.segments[i] != expected.segments[i])
            throw std::runtime_error("reused finish active segment differs from fresh result");
}

void checkFinishReuse(const GenomeReferenceData& reference, const MappingRead& read, const Settings& settings) {
    HistoryPool histories; histories.reset();
    ExtensionCache extensions; extensions.reset();
    TransitionCache transitions; transitions.reset();
    AlignmentWindow window{}; window.alive = true;
    TransitionEngine engine(reference, read, window, settings, histories, extensions, transitions);
    const auto pathFrom = [&](std::initializer_list<Segment> segments, Score score) {
        PathState path{};
        for (const auto& segment : segments) {
            if (path.blocks) path.history = histories.append(path.history, path.last);
            path.last = segment;
            ++path.blocks;
            path.counts.matches += segment.length;
        }
        path.first_read = segments.begin()->read;
        path.first_genome = segments.begin()->genome;
        path.read_end = path.last.read + path.last.length - 1;
        path.genome_end = path.last.genome + path.last.length - 1;
        path.counts.unique = path.blocks;
        path.counts.anchors = 1;
        path.score = score;
        return path;
    };
    const auto multi = pathFrom({{0, 100, 30, absent, 0, {1, 0, 1}},
                                {30, 200, 30, absent, 0, {1, 0, 1}},
                                {60, 300, 40, absent, 0, {}}}, 100);
    const auto single = pathFrom({{0, 500, 100, absent, 0, {}}}, 90);
    // First junction succeeds and modifies motif metadata; the second then
    // rejects the short internal exon, leaving a partially finished object.
    const auto rejected = pathFrom({{0, 100, 30, absent, 0, {1, 0, 1}},
                                   {30, 200, 30, absent, 0, {1, 0, 1}},
                                   {60, 300, 2, absent, 0, {1, 0, 1}},
                                   {62, 400, 38, absent, 0, {}}}, 75);
    FinishedPath reused;
    const auto checkSuccess = [&](const PathState& path) {
        FinishedPath fresh;
        if (!finish(path, engine, fresh) || !finish(path, engine, reused))
            throw std::runtime_error("finish reuse fixture unexpectedly rejected");
        checkFinishedMetadata(reused, fresh);
        if (reused.seeds != fresh.seeds || reused.witness != fresh.witness)
            throw std::runtime_error("finish retained a stale seed witness");
        return fresh;
    };
    WindowResults retained; retained.reset(10);
    std::array<Score, 2> mate_scores{};
    const auto first = checkSuccess(multi);
    if (!reused.spliced || reused.motif_counts[1] != 2 || reused.motif_strand != 1)
        throw std::runtime_error("splice reuse fixture did not populate motif metadata");
    reused.seeds = {0, 1, 2}; reused.witness = 17;
    retained.retain(std::move(reused), 100, mate_scores);
    if (retained.size() != 1 || retained[0].seeds != std::vector<std::uint32_t>{0, 1, 2} || retained[0].witness != 17)
        throw std::runtime_error("accepted move lost legacy seed witness");
    checkFinishedMetadata(retained[0], first);

    const auto second = checkSuccess(single);
    reused.seeds = {3}; reused.witness = 18;
    retained.retain(std::move(reused), 100, mate_scores);
    if (retained.size() != 2 || retained[1].seeds != std::vector<std::uint32_t>{3} || retained[1].witness != 18)
        throw std::runtime_error("second accepted move lost legacy seed witness");
    checkFinishedMetadata(retained[1], second);

    // An ineligible candidate is not moved. Its owned seed vector and metadata
    // must be safe to clear/repopulate on the following finish attempt.
    reused.score = 1; reused.mate = 0; reused.seeds = {9}; reused.witness = 19;
    retained.retain(std::move(reused), 1, mate_scores);
    if (retained.size() != 1 || reused.seeds != std::vector<std::uint32_t>{9} || reused.witness != 19)
        throw std::runtime_error("retention rejection consumed the caller's candidate");
    if (finish(rejected, engine, reused) || !reused.spliced || reused.motif_counts[1] != 1 ||
        reused.mapped != 100 || reused.blocks != 4 || reused.mate != -1)
        throw std::runtime_error("short-overhang fixture did not reject after changing metadata");
    if (!reused.seeds.empty() || reused.witness != absent)
        throw std::runtime_error("rejected finish retained legacy seed witness");
    checkSuccess(single);
    checkSuccess(multi);
}

int main() {
    try {
        if (std::holds_alternative<Failure>(match_run::initialize())) return 1;
        constexpr std::array<std::array<unsigned, 4>, 6> motifs{{
            {2,3,0,2}, {1,3,0,1}, {2,1,0,2}, {1,3,2,1}, {0,3,0,1}, {2,3,0,3}}};
        for (unsigned code = 0; code < 65536; ++code) {
            const std::array<unsigned, 4> bases{code & 15, (code >> 4) & 15, (code >> 8) & 15, code >> 12};
            unsigned expected = 0;
            for (unsigned i = 0; i < motifs.size(); ++i) if (bases == motifs[i]) expected = i + 1;
            if (spliceMotif(BaseCode(bases[0]), BaseCode(bases[1]), BaseCode(bases[2]), BaseCode(bases[3])) != expected)
                throw std::runtime_error("motif table disagrees with legacy classification");
        }
        auto bases = std::make_shared<std::vector<BaseCode>>(4096, BaseCode::A);
        auto storage = std::make_shared<GenomeStorage>();
        storage->metadata = {{{ChromosomeId{0}, "chr", GenomeOffset{0}, 4000}}, GenomeOffset{4096}, "workspace-test"};
        storage->sequence_storage = bases; storage->forward = *bases;
        auto reference = std::make_shared<GenomeReferenceData>(storage, std::vector<SjdbEntry>{}, std::vector<BaseCode>{}, 16);
        Settings settings{};
        auto& c = settings.common;
        c.alignIntronMin = 21; c.alignSJoverhangMin = 5; c.alignSJDBoverhangMin = 3;
        c.alignSJstitchMismatchNmax = {0, -1, 0, 0}; c.alignTranscriptsPerWindowNmax = 100;
        c.alignSoftClipAtReferenceEnds = true; c.outFilterIntronMotifs = "None";
        c.outFilterIntronStrands = "None"; c.outSAMstrandField = "None";
        c.outFilterMismatchNoverLmax = .3; c.outFilterMultimapScoreRange = 1;
        settings.score = {0, -8, -4, -8, -2, -2, -2, -2, 1, 2, -.25};
        GraphWorkspace scratch("test", settings, "test", true);
        scratch.preallocate({});
        auto prepared = prepareSingleFastq("@se", std::string(100, 'A'), std::string(100, 'I'), 0);
        const auto read = prepared.mapping.view();
        checkFinishReuse(*reference, read, settings);
        AlignmentWindow window{}; window.alive = true;
        for (unsigned repeat = 0; repeat < 2; ++repeat) for (unsigned count : {1, 2, 4, 12, 24, 3, 1}) {
            window.seeds.clear();
            for (unsigned i = 0; i < count; ++i)
                window.seeds.push_back({{i * 3}, {100 + i * 3}, 12, 1, true, MateId::First, {}});
            TransitionEngine engine(*reference, read, window, settings, scratch.histories, scratch.extensions, scratch.transitions);
            allocations = 0; counting = true;
            scratch.solve(engine);
            counting = false;
            if (allocations) throw std::runtime_error("SE solve allocated heap memory");
        }
        // Include splice, deletion, insertion and a recovered long-tail join.
        (*bases)[130] = BaseCode::G; (*bases)[131] = BaseCode::T;
        (*bases)[198] = BaseCode::A; (*bases)[199] = BaseCode::G;
        GraphWorkspace oracle("test", settings, "oracle");
        GraphWorkspace legacy("test", settings, "legacy");
        for (unsigned gap : {0, 3, 70}) {
            window.seeds = {{{0}, {100}, 12, 1, true, MateId::First, {}},
                {{12}, {112}, 18, 1, true, MateId::First, {}},
                {{30}, {130 + gap}, 12, 1, true, MateId::First, {}},
                {{42}, {142 + gap}, 12, 1, true, MateId::First, {}}};
            TransitionEngine engine(*reference, read, window, settings, scratch.histories, scratch.extensions, scratch.transitions);
            allocations = 0; counting = true;
            scratch.solve(engine);
            counting = false;
            if (allocations) throw std::runtime_error("gapped SE solve allocated heap memory");
        }
        // Exercise both the <=2-seed emitter and general-state loop, including
        // legacy vector witnesses. The independent exhaustive solver constructs
        // a fresh FinishedPath for every visit and uses batch result retention.
        for (unsigned gap : {0, 3, 70}) for (unsigned count : {1, 2, 4}) {
            window.seeds = {{{0}, {100}, 12, 1, true, MateId::First, {}},
                {{12}, {112}, 18, 1, true, MateId::First, {}},
                {{30}, {130 + gap}, 12, 1, true, MateId::First, {}},
                {{42}, {142 + gap}, 12, 1, true, MateId::First, {}}};
            window.seeds.resize(count);
            scratch.mate_scores = {}; legacy.mate_scores = {}; oracle.mate_scores = {};
            TransitionEngine production_engine(*reference, read, window, settings,
                scratch.histories, scratch.extensions, scratch.transitions);
            TransitionEngine legacy_engine(*reference, read, window, settings,
                legacy.histories, legacy.extensions, legacy.transitions);
            TransitionEngine oracle_engine(*reference, read, window, settings,
                oracle.histories, oracle.extensions, oracle.transitions);
            scratch.solve(production_engine);
            legacy.solve(legacy_engine);
            oracle.solveExhaustive(oracle_engine);
            if (scratch.results.size() != oracle.results.size() || legacy.results.size() != oracle.results.size() ||
                scratch.mate_scores != oracle.mate_scores || legacy.mate_scores != oracle.mate_scores)
                throw std::runtime_error("production finish reuse changed oracle result counts or mate scores");
            for (std::size_t i = 0; i < oracle.results.size(); ++i) {
                checkFinishedMetadata(scratch.results[i], oracle.results[i]);
                checkFinishedMetadata(legacy.results[i], oracle.results[i]);
                if (legacy.results[i].seeds != oracle.results[i].seeds)
                    throw std::runtime_error("legacy finish reuse changed oracle seed order");
            }
        }
        // Exhaustion must report a failure rather than silently grow/truncate.
        WorkVector<unsigned> tiny; tiny.freeze(1); tiny.push_back(1);
        bool failed = false;
        try { tiny.push_back(2); } catch (const WorkspaceCapacity&) { failed = true; }
        if (!failed || tiny.size() != 1) throw std::runtime_error("fixed vector expanded");
        failed = false;
        try { scratch.preallocate({1, 0}); } catch (const WorkspaceCapacity&) { failed = true; }
        if (!failed) throw std::runtime_error("insufficient workspace budget accepted");
        // Oversize input reaches the production Capacity catch, with no partial output.
        const auto api = std::get<std::shared_ptr<const ISingleStitcher>>(makeKrinonSingleStitcher(reference));
        SingleStitchConfig config{c, {false, false}};
        config.common.alignTranscriptsPerReadNmax = 10000;
        window.seeds.resize(16385, window.seeds.front());
        WindowBatch windows{reference->view().generation, {window}, {}};
        auto single = SingleMappingRead::fromPrepared(MappingRead(read));
        CandidateSet out;
        auto workspace_result = api->createWorkspace(config, settings.score, reference->view(), {}, {});
        auto workspace = std::get<std::unique_ptr<StageWorkspace>>(std::move(workspace_result));
        const auto status = api->stitchSingle(single, windows, reference->view(), config, settings.score, *workspace, out);
        const auto* failure = std::get_if<Failure>(&status);
        if (!failure || failure->kind != ErrorKind::Capacity || !out.candidates.empty())
            throw std::runtime_error("SE capacity exhaustion did not report an empty failed result");
        std::cout << "65,536 motif combinations verified; SE internal solve: zero allocations across changing windows; explicit capacity failures verified\n";
    } catch (const std::exception& e) {
        counting = false; std::cerr << e.what() << '\n'; return 1;
    }
}
