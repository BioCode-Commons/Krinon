// Compile the implementation into the test translation unit to measure allocations inside solve().
// Candidate and SAM output allocation belongs to the caller.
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

void checkSharedEdges() {
    SharedSplices graph;
    graph.nodes[0] = {120, 180};
    graph.nodes[1] = {210, 270};
    SharedSplices::Cursor cursor{2, SharedSplices::pending, 0, 3};
    // One-base open tail. A contiguous read seed of length upper - start
    // permits donors in [start + 1, upper] before the actual split is known.
    const auto allows = [&](unsigned start, unsigned upper, int gap, unsigned minimum = 60) {
        AlignmentWindow w{};
        w.seeds = {{{50}, {start}, 1, 1, true, MateId::Second, JunctionId{0}},
                   {{51}, {start + 1 + gap}, upper - start, 1, true, MateId::Second, JunctionId{0}}};
        const auto relation = geometry(w.seeds[0], w.seeds[1]);
        return graph.admits(cursor, initialPath(w, 0), w.seeds[1], relation, minimum);
    };
    if (allows(100,119,60) || !allows(100,120,60) || !allows(119,120,60) || allows(120,121,60))
        throw std::runtime_error("wrong inclusive donor bounds");
    if (allows(100,270,61) || !allows(100,271,61) || !allows(185,210,60))
        throw std::runtime_error("unclosed first block skipped the last acceptor on equality");
    if (!allows(100,119,59) || !allows(100,119,0,0) || !allows(100,119,-1,0))
        throw std::runtime_error("short deletion or nonpositive gap required a splice");
    cursor.begin = 0;
    if (allows(185,210,60) || allows(100,271,61))
        throw std::runtime_error("closed first block allowed a different successor");
    cursor.count = 1;
    if (!allows(185,210,60) || allows(185,209,60))
        throw std::runtime_error("wrong second shared successor");
    cursor.count = 2;
    if (!allows(210,235,61))
        throw std::runtime_error("exhausted chain constrained the second mate");
}

// Keep the old terminal scan as an independent check on the active chain.
// The same graph is reused across sibling paths, including rejected joins.
void checkSharedSplices(const TransitionEngine& engine) {
    struct Block { unsigned start, end; int code; };
    SharedSplices graph;
    const auto check = [&](std::initializer_list<Block> second, bool expected, unsigned shared) {
        FinishedPath path;
        std::uint64_t read = 0;
        const auto add = [&](Block b, unsigned mate) {
            auto& s = path.segments[path.blocks++];
            s.read = read;
            s.genome = b.start;
            s.length = b.end - b.start;
            s.mate = mate;
            s.following.code = b.code;
            read += s.length + (b.code == -2);
        };
        add({100, 120, 1}, 0);
        add({180, 190, -1}, 0);
        add({195, 210, 0}, 0);
        add({270, 280, -2}, 0);
        add({280, 310, -3}, 0);
        read = engine.read.mates[1].combined_forward_interval.begin.value;
        for (auto b : second) add(b, 1);
        auto original = path;
        if (checkBlocks(original, engine, 0) != expected)
            throw std::runtime_error("unexpected terminal splice check in fixture");
        SharedSplices::Cursor cursor;
        bool ok = true;
        for (unsigned j = 1; ok && j < path.blocks; ++j)
            ok = graph.close(cursor, path.segments[j-1], path.segments[j], j);
        if (ok != expected || cursor.second != 5 || cursor.size != 2 || cursor.count != shared ||
            (ok && !checkBlocks(path, engine, cursor.second)))
            throw std::runtime_error("shared splice chain disagrees with the terminal scan");
    };
    // Two shared junctions despite different exon lengths and intervening indels.
    check({{105,120,1}, {180,185,-2}, {185,210,0}, {270,315,0}}, true, 2);
    check({{105,121,1}, {180,210,0}, {270,315,0}}, false, 0);
    check({{105,120,1}, {180,210,0}, {271,315,0}}, false, 1);
    // The first closed block ends exactly at, then one base beyond, acceptor 180.
    check({{150,180,-2}, {180,210,1}, {270,315,0}}, false, 0);
    check({{150,181,-1}, {186,210,1}, {270,315,0}}, true, 1);
    // Either splice chain may end first. Touching mates have zero overlap.
    check({{105,120,1}, {180,230,0}}, true, 1);
    check({{105,120,1}, {180,210,0}, {270,300,1}, {360,380,0}}, true, 2);
    check({{310,330,1}, {390,410,0}}, true, 0);
}

void checkDenseBounds(const GenomeReferenceData& reference, Settings settings) {
    settings.score.scoreGenomicLengthLog2scale = 0;
    settings.score.sjdbScore = 2;
    settings.common.outFilterMultimapScoreRange = 1;
    GraphWorkspace direct("test", settings, "paired-test");
    GraphWorkspace::Successors links;
    PairedPathBounds bounds;
    auto read = preparePairedFastq("@dense/1", std::string(150, 'A'), std::string(150, 'I'),
        "@dense/2", std::string(109, 'T'), std::string(109, 'I'), 0).mapping.view();
    AlignmentWindow w{};
    // Genome coordinate zero bounds the anchor's left extension. Later roots have room to extend,
    // but the anchor is the sole legal start and ends the path.
    w.seeds.assign(8, WindowSeed{{140}, {300}, 10, 1, false, MateId::First, {}});
    w.seeds.front().genome_start.value = 0;
    w.seeds.front().anchor = true;
    w.last_anchor = 0;
    links.buildPaired(w, false);
    TransitionEngine engine(reference, read, w, settings, direct.histories, direct.extensions, direct.transitions);
    bounds.build(engine, links.mask);
    for (Score best : {12, 11, 1}) {
        if (!direct.solveDirect<true, true>(engine, &links, &bounds, best) ||
            direct.results.size() != unsigned(best <= 11) ||
            (direct.results.size() && direct.results[0].score != 10))
            throw std::runtime_error("paired root pruning lost an anchor cutoff or threshold tie");
    }
    const std::vector<SjdbEntry> starts{
        {{0}, {{800}, {860}}, {{800}, {860}}, Strand::Plus, Motif::GT_AG, 0, 0, {784}, {860}}};
    const auto possible = std::make_shared<JunctionFilter>(starts);
    const auto empty = std::make_shared<JunctionFilter>(std::span<const SjdbEntry>{});
    w.last_anchor.reset();
    for (const auto orientation : {Orientation::Forward, Orientation::Reverse})
    for (const bool revert : {false, true}) {
        read.revert_strand = revert;
        w.orientation = orientation;
        const unsigned m = (orientation == Orientation::Reverse) != revert;
        const auto first = static_cast<MateId>(m), second = static_cast<MateId>(m ^ 1);
        const auto split = read.mates[m].clipped_length + 1;
        w.seeds.assign(8, WindowSeed{{split + 90}, {860}, 10, 1, true, second, {}});
        w.seeds[0] = {{0}, {400}, split - 1, 1, true, first, {}};
        w.seeds[1] = {{split + 10}, {720}, 80, 1, true, second, {}};
        links.buildPaired(w, false);
        const auto gain = [&] {
            TransitionEngine trial(reference, read, w, settings, direct.histories, direct.extensions, direct.transitions);
            bounds.build(trial, links.mask);
            const auto& a = bounds.points[0];
            const auto& b = bounds.points[1];
            if (bounds.gain(a, b) != a.right + b.left + b.length)
                throw std::runtime_error("paired root bound altered a mate change");
            return bounds.gain(b, bounds.points[2]);
        };
        settings.junction_filter = possible;
        if (gain() != 12) throw std::runtime_error("reachable annotation lost its bonus");
        settings.junction_filter = empty;
#if !defined(KRINON_KEEP_PAIRED_EDGE_BONUS) && !defined(KRINON_KEEP_LOOSE_PAIRED_BOUNDS)
        if (gain() != 10) throw std::runtime_error("unreachable annotation earned a bonus");
#endif
        w.seeds[1].sjdb = JunctionId{0};
        if (gain() != 12) throw std::runtime_error("synthetic donor lost its bonus");
    }
}

int main() {
    try {
        checkSharedEdges();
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
        checkDenseBounds(*reference, settings);
        GraphWorkspace scratch("test", settings, "test", true);
        scratch.preallocate({});
        auto prepared = prepareSingleFastq("@se", std::string(100, 'A'), std::string(100, 'I'), 0);
        const auto read = prepared.mapping.view();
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
        // A dense window exceeds the small graph pool but fits a depth-first walk.
        // Compare with a graph that can retain every intermediate path.
        {
            GraphWorkspace small("test", settings, "test", true);
            small.preallocate({3 * 1024 * 1024, 0});
            AlignmentWindow dense{};
            for (unsigned i = 0; i < 21; ++i)
                dense.seeds.push_back({{i * 3}, {100 + i * 3}, 12, 1, true, MateId::First, {}});
            TransitionEngine limited(*reference, read, dense, settings, small.histories, small.extensions, small.transitions);
            TransitionEngine full(*reference, read, dense, settings, scratch.histories, scratch.extensions, scratch.transitions);
            bool exhausted = false;
            try { small.solveGraph(limited, nullptr); } catch (const WorkspaceCapacity&) { exhausted = true; }
            if (!exhausted) throw std::runtime_error("dense test did not fill the graph");
            small.mate_scores = scratch.mate_scores = {};
            scratch.solveGraph(full, nullptr);
            small.solve(limited);
            if (!scratch.results.size() || scratch.results.size() != small.results.size() ||
                scratch.mate_scores != small.mate_scores)
                throw std::runtime_error("dense window changed retained candidates");
            for (std::size_t i = 0; i < scratch.results.size(); ++i) {
                const auto& a = scratch.results[i];
                const auto& b = small.results[i];
                if (a.score != b.score || a.counts != b.counts || a.blocks != b.blocks ||
                    !std::equal(a.segments.begin(), a.segments.begin() + a.blocks, b.segments.begin()))
                    throw std::runtime_error("dense window changed a retained alignment");
            }
        }
        // Include splice, deletion, insertion and a recovered long-tail join.
        (*bases)[130] = BaseCode::G; (*bases)[131] = BaseCode::T;
        (*bases)[198] = BaseCode::A; (*bases)[199] = BaseCode::G;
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
        {
            auto pair = preparePairedFastq("@nodes/1", std::string(180, 'A'), std::string(180, 'I'),
                "@nodes/2", std::string(180, 'T'), std::string(180, 'I'), 0);
            TransitionEngine engine(*reference, pair.mapping.view(), window, settings,
                scratch.histories, scratch.extensions, scratch.transitions);
            checkSharedSplices(engine);
        }
#ifndef KRINON_KEEP_PAIRED_HISTORY
        // Every path here opens at most one block, at the mate gap.
        // Thousands of sibling paths must fit a pool frozen at one node.
        auto pair = preparePairedFastq("@pe/1", std::string(60, 'A'), std::string(60, 'I'),
            "@pe/2", std::string(60, 'T'), std::string(60, 'I'), 0);
        auto paired_settings = settings;
        paired_settings.score.scoreGenomicLengthLog2scale = 0;
        GraphWorkspace direct("test", paired_settings, "paired-test");
        direct.histories.preallocate(1);
        for (const unsigned count : {13u, 16u, 13u}) {
            window.seeds.clear();
            for (unsigned i = 0; i < count; ++i)
                window.seeds.push_back({{3 * i}, {300 + 3 * i}, 3, 1, true, MateId::First, {}});
            window.seeds.push_back({{61}, {310}, 10, 1, true, MateId::Second, {}});
            GraphWorkspace::Successors successors;
            successors.buildPaired(window, true);
            TransitionEngine engine(*reference, pair.mapping.view(), window, paired_settings,
                direct.histories, direct.extensions, direct.transitions);
            const bool completed = direct.solveDirect<true, true>(engine, &successors);
            if (completed != (count == 13))
                throw std::runtime_error("unexpected paired walk attempt limit");
            if (completed && (direct.results.size() != 1 || direct.results[0].score != 120))
                throw std::runtime_error("recycling a history node changed a retained candidate");
            if (!completed) {
                // The final-selection walk keeps a single history node even
                // past the old attempt limit. Full enumeration still restarts.
                if (!direct.solveDirect<true, true>(engine, &successors, nullptr, Score{0}) ||
                    direct.results.size() != 1 || direct.results[0].score != 120)
                    throw std::runtime_error("long final-selection walk lost the best pair");
                GraphWorkspace fallback("test", paired_settings, "paired-test");
                TransitionEngine retry(*reference, pair.mapping.view(), window, paired_settings,
                    fallback.histories, fallback.extensions, fallback.transitions);
                fallback.solve(retry);
                if (fallback.results.size() != 1 || fallback.results[0].score != 120)
                    throw std::runtime_error("graph restart lost the best pair");
            }
        }
#endif
        // A fixed-capacity search reports exhaustion explicitly.
        WorkVector<unsigned> tiny; tiny.freeze(1); tiny.push_back(1);
        bool failed = false;
        try { tiny.push_back(2); } catch (const WorkspaceCapacity&) { failed = true; }
        if (!failed || tiny.size() != 1) throw std::runtime_error("fixed vector expanded");
        failed = false;
        try { scratch.preallocate({1, 0}); } catch (const WorkspaceCapacity&) { failed = true; }
        if (!failed) throw std::runtime_error("insufficient workspace budget accepted");
        // Oversize input triggers the production Capacity handler and leaves the output empty.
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
