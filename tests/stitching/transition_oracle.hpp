#include "../../stitching/krinon_compact_direct.hpp"
#include "../../stitching/krinon_compact.hpp"
#pragma once

#include "../../stitching/stitch_detail.hpp"
#include "../../stitching/krinon_state.hpp"
#include <stdexcept>

// Independent STAR transcript representation and transfer kernel. In particular
// this does not use the graph's local transition cache or boundary bookkeeping.
inline void verifyTransitions(const krinon::star2711b::GenomeReferenceData& reference,
    const krinon::star2711b::MappingRead& read, const krinon::star2711b::AlignmentWindow& window,
    const krinon::star2711b::krinon_stitch::Settings& settings) {
    using namespace krinon::star2711b;
    using namespace krinon_stitch;
    namespace st = stitch_detail;
    st::Genome genome;
    genome.G = reinterpret_cast<const char*>(reference.starGenome().data());
    genome.nGenome = reference.starGenome().size();
    for (const auto& j : reference.junctions()) {
        genome.sjdbStart.push_back(j.lookup_intron.begin.value);
        genome.sjdbEnd.push_back(j.lookup_intron.end.value - 1);
        genome.sjdbMotif.push_back(static_cast<unsigned char>(j.motif));
        genome.sjdbStrand.push_back(static_cast<unsigned char>(j.strand));
        genome.sjdbShiftLeft.push_back(j.shift_left);
        genome.sjdbShiftRight.push_back(j.shift_right);
    }
    genome.sjdbN = reference.junctions().size();
    st::Parameters parameters;
    parameters.alignIntronMin = settings.common.alignIntronMin;
    parameters.alignIntronMax = settings.common.alignIntronMax;
    parameters.alignSJstitchMismatchNmax = settings.common.alignSJstitchMismatchNmax;
    parameters.outFilterMismatchNoverLmax = settings.common.outFilterMismatchNoverLmax;
    parameters.alignInsertionFlush.flushRight = settings.common.insertion_flush_right;
    parameters.alignEndsType.ext = settings.force;
    parameters.alignMatesGapMax = settings.mate_gap;
    parameters.alignEndsProtrude.nBasesMax = settings.protrusion;
    parameters.scoreGap = settings.score.scoreGap;
    parameters.scoreGapNoncan = settings.score.scoreGapNoncan;
    parameters.scoreGapGCAG = settings.score.scoreGapGCAG;
    parameters.scoreGapATAC = settings.score.scoreGapATAC;
    parameters.scoreDelOpen = settings.score.scoreDelOpen;
    parameters.scoreDelBase = settings.score.scoreDelBase;
    parameters.scoreInsOpen = settings.score.scoreInsOpen;
    parameters.scoreInsBase = settings.score.scoreInsBase;
    parameters.scoreStitchSJshift = settings.score.scoreStitchSJshift;
    parameters.pGe.sjdbScore = settings.score.sjdbScore;
    HistoryPool histories;
    ExtensionCache extensions;
    TransitionCache transitions;
    histories.reset(); extensions.reset(); transitions.reset();
    TransitionEngine engine(reference, read, window, settings, histories, extensions, transitions);
    StitchGraph graph;
    CompactTransitions compact;
    DirectTransitions direct;
    const auto visit = [&](auto&& self, const PathState& from, std::uint64_t exon) -> void {
        for (std::uint32_t j = from.last_seed + 1; j < window.seeds.size(); ++j) {
            std::array<Segment, block_capacity> segments;
            histories.unpack(from, segments);
            st::Transcript expected;
            expected.nExons = from.blocks;
            expected.rStart = from.first_read; expected.gStart = from.first_genome;
            expected.nMatch = from.counts.matches; expected.nMM = from.counts.mismatches;
            expected.nGap = from.counts.gaps; expected.lGap = from.counts.gap_bases;
            expected.nDel = from.counts.deletions; expected.lDel = from.counts.deletion_bases;
            expected.nIns = from.counts.insertions; expected.lIns = from.counts.insertion_bases;
            for (unsigned b = 0; b < from.blocks; ++b) {
                const auto& s = segments[b];
                expected.exons[b][st::EX_R] = s.read; expected.exons[b][st::EX_G] = s.genome;
                expected.exons[b][st::EX_L] = s.length; expected.exons[b][st::EX_iFrag] = s.mate;
                expected.exons[b][st::EX_sjA] = s.junction;
                expected.canonSJ[b] = s.following.code; expected.sjAnnot[b] = s.following.annotation;
                expected.sjStr[b] = s.following.strand;
                expected.shiftSJ[b][0] = s.following.left; expected.shiftSJ[b][1] = s.following.right;
            }
            const auto& seed = window.seeds[j];
            const auto relation = geometry(window.seeds[from.last_seed], seed);
            // STAR's window wrapper rejects covered pieces before its SJDB shortcut.
            auto score = relation.covered ? -1000001 : st::stitchAlignToTranscript(
                from.read_end, from.genome_end, seed.read_start.value, seed.genome_start.value,
                seed.length, static_cast<unsigned>(seed.mate), seed.sjdb.encoded(), parameters,
                reinterpret_cast<const char*>(engine.sequence.data()), genome, &expected, read.budget.mismatch_limit);
            if (!relation.covered && from.blocks < block_capacity && from.last.mate == static_cast<unsigned>(seed.mate) &&
                relation.read_gap == relation.genome_gap) {
                // Explicitly approved difference: STAR short-read's 999 motif
                // rejects ungapped stitching. Verify the new non-splice case
                // independently by scoring just the uncovered bases and gap.
                if (score > -1000000) throw std::runtime_error("legacy ungapped rejection changed");
                score = static_cast<int>(relation.length);
                expected.nMatch += relation.length;
                for (int offset = 1; offset <= relation.read_gap; ++offset) {
                    const auto r = engine.sequence[from.read_end + offset];
                    const auto g = engine.genome[from.genome_end + offset];
                    if (static_cast<unsigned>(r) >= 4 || static_cast<unsigned>(g) >= 4) continue;
                    if (r == g) { ++score; ++expected.nMatch; }
                    else { --score; ++expected.nMM; }
                }
                if (expected.nMM > read.budget.mismatch_limit) score = -1000007;
                else {
                    const auto last = expected.nExons - 1;
                    expected.exons[last][st::EX_L] += seed.read_start.value + seed.length - 1 - from.read_end;
                    expected.exons[last][st::EX_iFrag] = static_cast<unsigned>(seed.mate);
                    expected.exons[last][st::EX_sjA] = seed.sjdb.encoded();
                }
            }
            PathState actual, domain_actual;
            TailDomain domain;
            const auto hits = transitions.hits, misses = transitions.misses;
            const auto domain_accepted = engine.join(from, j, relation, domain_actual, &domain);
            if (transitions.hits != hits || transitions.misses != misses)
                throw std::runtime_error("domain transition touched the segment cache counters");
            const auto accepted = engine.join(from, j, relation, actual);
            // The shared pool interns identical histories, so this compares all
            // active geometry and metadata, including failed-output state.
            if (domain_accepted != accepted || !(domain_actual == actual))
                throw std::runtime_error("domain and cached transition states differ");
            const auto size_before = graph.exons.size() + graph.connectors.size();
            if (accepted != (score > -1000000)) throw std::runtime_error("STAR transition acceptance differs");
            if (!accepted) {
                if (graph.exons.size() + graph.connectors.size() != size_before)
                    throw std::runtime_error("failed transition allocated an edge");
                continue;
            }
            if (actual.score != from.score + score || actual.blocks != expected.nExons ||
                actual.counts.matches != expected.nMatch || actual.counts.mismatches != expected.nMM ||
                actual.counts.gaps != expected.nGap || actual.counts.gap_bases != expected.lGap ||
                actual.counts.deletions != expected.nDel || actual.counts.deletion_bases != expected.lDel ||
                actual.counts.insertions != expected.nIns || actual.counts.insertion_bases != expected.lIns)
                throw std::runtime_error("STAR transition score/counts differ");
            histories.unpack(actual, segments);
            for (unsigned b = 0; b < actual.blocks; ++b) {
                const auto& s = segments[b];
                if (s.read != expected.exons[b][st::EX_R] || s.genome != expected.exons[b][st::EX_G] ||
                    s.length != expected.exons[b][st::EX_L] || s.mate != expected.exons[b][st::EX_iFrag] ||
                    s.junction != expected.exons[b][st::EX_sjA])
                    throw std::runtime_error("STAR transition exon differs");
                if (b + 1 < actual.blocks &&
                    (s.following.code != expected.canonSJ[b] || s.following.annotation != expected.sjAnnot[b] ||
                     s.following.strand != expected.sjStr[b] || s.following.left != expected.shiftSJ[b][0] ||
                     s.following.right != expected.shiftSJ[b][1]))
                    throw std::runtime_error("STAR transition boundary differs");
            }
            const auto step = graph.record(from, actual, exon, seed, histories);
            const auto compact_step=compact.record(from,actual,histories);
            const auto direct_step=direct.record(from,actual,histories);if(!(direct.apply(from,direct_step,histories)==actual))throw std::runtime_error("direct prototype differs from independent STAR transition");
            if(!(compact.apply(from,compact_step,histories)==actual))throw std::runtime_error("compact record/apply differs from independent STAR transition");
            if (!(graph.follow(from, step, histories) == actual))
                throw std::runtime_error("graph edge relaxation differs from validated transition");
            const auto& edge = graph.exons[step.exon];
            auto ledger = edge.score;
            if (step.connector != absent) {
                const auto& c = graph.connectors[step.connector];
                if (!c.from.isEnd() || c.to.isEnd() || from.last_seed >= j)
                    throw std::runtime_error("invalid connector topology");
                ledger += c.score;
            } else if (edge.from != graph.exons[exon].from || edge.predecessor != exon) {
                throw std::runtime_error("merged exon lost its starting port/witness");
            }
            if (edge.from.isEnd() || !edge.to.isEnd() || step.target_seed != j || ledger != score)
                throw std::runtime_error("invalid exon topology or duplicate seed score");
            self(self, actual, step.exon);
        }
    };
    for (std::uint32_t i = 0; i < window.seeds.size(); ++i) {
        const auto initial = initialPath(window, i);
        const auto edge = graph.seed(initial);
        visit(visit, initial, edge);
    }
}

// Probe every shorter/longer tail in the claimed normal interval, including
// failures. The interval is never trusted merely because its endpoints pass.
inline void verifyTailDomains(const krinon::star2711b::GenomeReferenceData& reference,
    const krinon::star2711b::MappingRead& read, const krinon::star2711b::AlignmentWindow& window,
    const krinon::star2711b::krinon_stitch::Settings& settings) {
    using namespace krinon::star2711b::krinon_stitch;
    HistoryPool histories;
    ExtensionCache extensions;
    TransitionCache transitions;
    histories.reset(); extensions.reset(); transitions.reset();
    TransitionEngine engine(reference, read, window, settings, histories, extensions, transitions);
    StitchGraph graph;
    CompactTransitions compact;
    DirectTransitions direct;
    for (std::uint32_t i = 0; i < window.seeds.size(); ++i) {
        const auto prototype = initialPath(window, i);
        const auto original_edge = graph.seed(prototype);
        for (std::uint32_t j = i + 1; j < window.seeds.size(); ++j) {
            if (window.seeds[i].mate != window.seeds[j].mate) continue;
            const auto relation = geometry(window.seeds[i], window.seeds[j]);
            PathState joined;
            TailDomain domain;
            const bool accepted = engine.join(prototype, j, relation, joined, &domain);
            if (!domain.contains(prototype.last.length)) throw std::runtime_error("tail domain excludes its prototype");
            GraphStep prepared;
            if (accepted) prepared = graph.record(prototype, joined, original_edge, window.seeds[j], histories);
            CompactStep compact_prepared;
            DirectStep direct_prepared;
            if(accepted){compact_prepared=compact.record(prototype,joined,histories);direct_prepared=direct.record(prototype,joined,histories);}
            const auto maximum = std::min(prototype.read_end, prototype.genome_end) + 1;
            for (std::uint64_t length = 1; length <= maximum; ++length) {
                if (!domain.contains(length)) continue;
                auto from = prototype;
                from.last.length = length;
                from.first_read = from.last.read = from.read_end + 1 - length;
                from.first_genome = from.last.genome = from.genome_end + 1 - length;
                from.score = static_cast<krinon::star2711b::Score>(length);
                from.counts.matches = length;
                PathState expected;
                if (engine.join(from, j, relation, expected) != accepted)
                    throw std::runtime_error("normal tail domain changed connection acceptance");
                if (!accepted) continue;
                const auto predecessor = graph.seed(from);
                const auto step = graph.rebase(from, prototype.last.length, prepared, predecessor);
                const auto stored=compact.stored(),closed=compact.closed();
                const auto compact_step=compact.reuse(from,compact_prepared);
                const auto direct_step=direct.reuse(from,direct_prepared);if(!(direct.apply(from,direct_step,histories)==expected))throw std::runtime_error("direct domain reuse differs from independent transition");
                if(compact.stored()!=stored||compact.closed()!=closed||!(compact.apply(from,compact_step,histories)==expected))throw std::runtime_error("compact domain reuse changed storage or full transition semantics");
                if (!(graph.follow(from, step, histories) == expected))
                    throw std::runtime_error("rebased normal edge differs from full connection kernel");
            }
        }
    }
}
