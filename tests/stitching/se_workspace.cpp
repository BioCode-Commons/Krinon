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
int main() {
    try {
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
                GraphWorkspace fallback("test", paired_settings, "paired-test");
                TransitionEngine retry(*reference, pair.mapping.view(), window, paired_settings,
                    fallback.histories, fallback.extensions, fallback.transitions);
                fallback.solve(retry);
                if (fallback.results.size() != 1 || fallback.results[0].score != 120)
                    throw std::runtime_error("graph restart lost the best pair");
            }
        }
#endif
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
