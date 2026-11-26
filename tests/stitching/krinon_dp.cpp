#include "../../stitching/krinon_stitch.hpp"
#include "../../stitching/krinon_state.hpp"
#include "../../stitching/single_stitch.hpp"
#include "../../stitching/paired_stitch.hpp"
#include "../../reference/genome.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../selection/star_select.hpp"

#include <algorithm>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>

using namespace krinon::star2711b;
namespace {
template<class T> T checked(Result<T> result) {
    if (const auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
    return std::get<T>(std::move(result));
}
void checked(Status result) {
    if (const auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
}
std::string snapshot(const CandidateSet& set) {
    std::ostringstream s;
    s << set.markers.legacy_map_marker << ':' << (set.best ? set.best->value : UINT64_MAX);
    for (const auto& window : set.windows) {
        s << 'W' << window.window.value;
        for (const auto id : window.ordered) s << ',' << id.value;
    }
    for (const auto& c : set.candidates) {
        s << 'C' << c.id.value << ',' << c.window.value << ',' << c.chromosome.value << ',' << int(c.orientation)
          << ',' << int(c.original_read_orientation) << ',' << (c.single_mate ? int(*c.single_mate) : -1)
          << ',' << c.read_start.value << ',' << c.original_read_start.value << ',' << c.read_length
          << ',' << c.genome_start.value << ',' << c.genome_length;
        const auto& m = c.metrics;
        s << 'M' << m.score << ',' << m.matches << ',' << m.mismatches << ',' << m.mapped_length
          << ',' << m.extension_length << ',' << m.gap_count << ',' << m.gap_bases << ',' << m.deletion_count
          << ',' << m.deletion_bases << ',' << m.insertion_count << ',' << m.insertion_bases << ',' << m.unique_seeds
          << ',' << m.anchor_seeds << ',' << m.intron_motif_counts[0] << ',' << m.intron_motif_counts[1]
          << ',' << m.intron_motif_counts[2] << ',' << int(m.motif_strand) << ',' << m.has_splice;
        for (const auto& b : c.blocks) s << 'B' << b.read_start.value << ',' << b.genome_start.value << ',' << b.length
            << ',' << int(b.mate) << ',' << (b.sjdb ? b.sjdb->value : UINT64_MAX);
        for (const auto& b : c.boundaries) s << 'J' << int(b.kind) << ',' << int(b.motif) << ',' << int(b.annotation)
            << ',' << int(b.strand) << ',' << b.shift_left << ',' << b.shift_right;
    }
    return s.str();
}
WindowSeed seed(std::uint64_t read, std::uint64_t genome, std::uint64_t length, unsigned mate = 0) {
    return {{read}, {genome}, length, 1, true, static_cast<MateId>(mate), {}};
}
std::string reverseComplement(std::string sequence) {
    std::reverse(sequence.begin(), sequence.end());
    for (auto& base : sequence) base = base == 'A' ? 'T' : base == 'C' ? 'G' : base == 'G' ? 'C' : base == 'T' ? 'A' : base;
    return sequence;
}
void checkBound(const GenomeReferenceData& reference, const MappingRead& read,
    const AlignmentWindow& window, const ScoreConfig& score, const CandidateSet& candidates) {
    const auto bound = krinon_stitch::windowScoreBound(reference, read, window, std::max(0, score.sjdbScore));
    for (const auto& candidate : candidates.candidates) {
        if (candidate.metrics.score > bound.maximum || (candidate.single_mate &&
            candidate.metrics.score > bound.mates[static_cast<unsigned>(*candidate.single_mate)]))
            throw std::runtime_error("window score bound underestimates a completed path");
    }
    const auto stopped = krinon_stitch::windowScoreBound(reference, read, window,
        std::max(0, score.sjdbScore), bound.maximum);
    if (stopped.maximum < bound.maximum)
        throw std::runtime_error("early score-bound termination lost the threshold");
}

std::string selectedSnapshot(const MappingRead& read, const CandidateSet& candidates,
    const SelectionConfig& config, LegacyRandomState& random) {
    SelectionResult selected;
    checked(makeStarAlignmentSelector()->select(read, candidates, config, random, selected));
    std::ostringstream out;
    out << selected.best_score << ':' << selected.candidate_count << ':' << selected.normalized_coordinates_valid;
    const auto emit = [&](CandidateId id) {
        CandidateSet one{};
        one.candidates.push_back(candidates.candidates[id.value]);
        one.candidates.back().id = CandidateId{0};
        out << snapshot(one);
    };
    if (selected.best) emit(*selected.best);
    for (const auto& alignment : selected.ordered) {
        out << alignment.primary << ':' << alignment.original_read_start.value << ':'
            << alignment.chromosome_relative_start;
        emit(alignment.candidate);
    }
    return out.str();
}

void compareSelection(const MappingRead& read, const CandidateSet& a, const CandidateSet& b, Score range) {
    for (const auto* order : {"Old_2.4", "Random"}) {
        for (const auto* primary : {"OneBestScore", "AllBestScore"}) {
            SelectionConfig config{range, 10000, 10, order, primary};
            LegacyRandomState left{std::mt19937(311), {}}, right = left;
            const auto expected = selectedSnapshot(read, a, config, left);
            const auto actual = selectedSnapshot(read, b, config, right);
            if (expected != actual ||
                left.engine != right.engine)
                throw std::runtime_error(std::string("window pruning changed selection or random consumption ") +
                    order + "/" + primary + "\nexpected=" + expected + "\nactual=" + actual);
        }
    }
}
}

int main() {
    try {
        std::mt19937 random(271111);
        std::string text(3000, 'A');
        for (auto& base : text) base = "ACGT"[random() % 4];
        text.replace(120, 2, "GT"); text.replace(178, 2, "AG");
        text.replace(700, 300, std::string(300, 'A'));
        auto bases = std::make_shared<std::vector<BaseCode>>(4096, BaseCode::GenomePadding);
        for (unsigned i = 0; i < text.size(); ++i) (*bases)[i] = static_cast<BaseCode>(std::string_view("ACGT").find(text[i]));
        auto storage = std::make_shared<GenomeStorage>();
        storage->metadata = {{{ChromosomeId{0}, "chr", GenomeOffset{0}, text.size()}}, GenomeOffset{4096}, "dp-test"};
        storage->sequence_storage = bases; storage->forward = *bases;
        std::vector<SjdbEntry> junctions{{{0}, {{120}, {180}}, {{120}, {180}}, Strand::Plus, Motif::GT_AG, 0, 0, {104}, {180}}};
        auto reference = std::make_shared<GenomeReferenceData>(storage, junctions, std::vector<BaseCode>{}, 16);
        const auto view = reference->view();
        const auto star_single = checked(makeStarSingleStitcher(reference));
        const auto krinon_single = checked(makeKrinonSingleStitcher(reference));
        const auto star_pair = checked(makeStarPairedStitcher(reference));
        const auto krinon_pair = checked(makeKrinonPairedStitcher(reference));
        StitchCommonConfig common{};
        common.alignIntronMin = 21; common.alignSJoverhangMin = 5; common.alignSJDBoverhangMin = 3;
        common.alignSJstitchMismatchNmax = {0, -1, 0, 0};
        common.alignTranscriptsPerReadNmax = 10000; common.alignEndsType = "Local";
        common.alignSoftClipAtReferenceEnds = true; common.outFilterIntronMotifs = "None";
        common.outFilterIntronStrands = "RemoveInconsistentStrands"; common.outSAMstrandField = "None";
        common.outFilterMismatchNoverLmax = 0.3; common.outFilterMultimapScoreRange = 1;
        common.alignSplicedMateMapLminOverLmate = 0.66;
        const ScoreConfig score{0, -8, -4, -8, -2, -2, -2, -2, 1, 2, -0.25};
        const CompatibilityLimits limits{650, 1024, 20, 10000, 255};
        std::uint64_t cases = 0;
        struct Example { std::string sequence; std::vector<WindowSeed> seeds; };
        std::vector<Example> examples;
        examples.push_back({text.substr(100, 60), {seed(0,100,12),seed(8,108,16),seed(22,122,10),seed(35,135,12),seed(48,148,12)}});
        examples.push_back({text.substr(100,20)+text.substr(180,30), {seed(0,100,12),seed(8,108,12),seed(20,180,12),seed(28,188,12),seed(40,200,10)}});
        examples.push_back({text.substr(400,20)+text.substr(425,30), {seed(0,400,12),seed(8,408,12),seed(20,425,12),seed(30,435,20)}});
        examples.push_back({text.substr(400,20)+"AAC"+text.substr(420,30), {seed(0,400,12),seed(8,408,12),seed(23,420,12),seed(35,432,18)}});
        examples.push_back({text.substr(600,20)+text.substr(650,3)+text.substr(680,20), {seed(0,600,12),seed(8,608,12),seed(20,650,3),seed(23,680,12),seed(31,688,12)}});
        examples.push_back({std::string(60,'A'), {seed(0,720,20),seed(10,730,20),seed(25,745,20),seed(40,760,20),seed(0,750,20),seed(30,780,30)}});
        examples.push_back({std::string(10,'A')+text.substr(0,40), {seed(10,0,15),seed(25,15,20)}});
        examples.push_back({text.substr(2980,20)+std::string(20,'A'), {seed(0,2980,10),seed(10,2990,10)}});
        examples.push_back({text.substr(400,20)+text.substr(415,30), {seed(0,400,20),seed(20,415,15),seed(35,430,15)}});
        for (unsigned mode = 0; mode < 8; ++mode) {
            common.alignTranscriptsPerWindowNmax = mode % 3 + 1;
            common.insertion_flush_right = mode & 1;
            common.alignSoftClipAtReferenceEnds = !(mode & 2);
            SingleStitchConfig single{common, {bool(mode & 4), bool(mode & 4)}};
            PairedStitchConfig paired{common, {{{bool(mode & 4), false}, {false, bool(mode & 4)}}}, mode & 2 ? 40ULL : 0ULL, 0, false};
            auto sw = checked(star_single->createWorkspace(single, score, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(single, score, view, limits, {}));
            auto sp = checked(star_pair->createWorkspace(paired, score, view, limits, {}));
            auto kp = checked(krinon_pair->createWorkspace(paired, score, view, limits, {}));
            for (unsigned example = 0; example < examples.size(); ++example) {
                auto data = examples[example];
                if (mode & 2) data.sequence[data.sequence.size()/2] = 'N';
                if (mode & 1) data.sequence[15] = data.sequence[15] == 'A' ? 'C' : 'A';
                std::stable_sort(data.seeds.begin(), data.seeds.end(), [](const auto& a, const auto& b) { return a.read_start.value < b.read_start.value; });
                auto prepared = prepareSingleFastq("@single", mode & 4 ? reverseComplement(data.sequence) : data.sequence, std::string(data.sequence.size(),'I'), cases);
                auto raw = prepared.mapping.view(); raw.budget.mismatch_limit = mode % 4;
                auto input = SingleMappingRead::fromPrepared(std::move(raw));
                for (unsigned mask = 1; mask < (1u << data.seeds.size()); ++mask) {
                    AlignmentWindow window{}; window.alive = true;
                    window.orientation = mode & 4 ? Orientation::Reverse : Orientation::Forward;
                    for (unsigned i = 0; i < data.seeds.size(); ++i) if (mask & (1u << i)) window.seeds.push_back(data.seeds[i]);
                    if (mask & 1) window.last_anchor = window.seeds.size() - 1;
                    if (example == 1 && mode % 2 == 0) for (auto& s : window.seeds) s.sjdb = JunctionId{0};
                    WindowBatch windows{view.generation, {window}, {}};
                    CandidateSet a,b;
                    checked(star_single->stitchSingle(input, windows, view, single, score, *sw, a));
                    checked(krinon_single->stitchSingle(input, windows, view, single, score, *kw, b));
                    checkBound(*reference, input.view(), window, score, a);
                    if (snapshot(a) != snapshot(b)) throw std::runtime_error("SE mode="+std::to_string(mode)+" example="+std::to_string(example)+" mask="+std::to_string(mask)+"\n"+snapshot(a)+"\n"+snapshot(b));
                    ++cases;
                }
            }
            for (unsigned trial = 0; trial < 128; ++trial) {
                const auto second_start = trial % 3 == 0 ? 140 : trial % 3 == 1 ? 260 : 95;
                auto first = text.substr(100, 60);
                auto second = reverseComplement(text.substr(second_start, 60));
                if (trial & 64) { first = reverseComplement(text.substr(second_start,60)); second = text.substr(100,60); }
                if (trial & 1) first[30] = 'N';
                auto prepared = preparePairedFastq("@pair/1",first,std::string(60,'I'),"@pair/2",second,std::string(60,'I'),cases);
                auto raw = prepared.mapping.view(); raw.budget.mismatch_limit = mode % 4;
                auto input = PairedMappingRead::fromPrepared(std::move(raw));
                AlignmentWindow window{}; window.alive = true;
                std::array<WindowSeed,6> seeds{seed(5,105,15),seed(20,120,20),seed(40,140,15),
                    seed(66,second_start+5,15,1),seed(81,second_start+20,20,1),seed(101,second_start+40,15,1)};
                if (trial & 64) {
                    window.orientation = Orientation::Reverse;
                    for (auto& s : seeds) s.mate = s.mate == MateId::First ? MateId::Second : MateId::First;
                }
                for (unsigned i = 0; i < seeds.size(); ++i) if (trial & (1u << i)) window.seeds.push_back(seeds[i]);
                if (window.seeds.empty()) continue;
                if (trial & 64) window.last_anchor = window.seeds.size() - 1;
                WindowBatch windows{view.generation,{window},{}};
                CandidateSet a,b;
                checked(star_pair->stitchPair(input,windows,view,paired,score,*sp,a));
                checked(krinon_pair->stitchPair(input,windows,view,paired,score,*kp,b));
                checkBound(*reference, input.view(), window, score, a);
                if (snapshot(a)!=snapshot(b)) throw std::runtime_error("PE mode="+std::to_string(mode)+" trial="+std::to_string(trial)+"\n"+snapshot(a)+"\n"+snapshot(b));
                ++cases;
            }
        }
        // Two predecessor seeds describe the same segment. Different arrivals
        // must still deliver candidates in DFS order after cell-wise evaluation,
        // including when the last compulsory anchor is inside the seed list.
        for (const auto capacity : {1u, 3u}) {
            auto options = common;
            options.alignTranscriptsPerWindowNmax = capacity;
            options.alignSoftClipAtReferenceEnds = true;
            SingleStitchConfig config{options, {false, false}};
            auto sw = checked(star_single->createWorkspace(config, score, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
            auto input = prepareSingleFastq("@converging", text.substr(400, 60), std::string(60, 'I'), 0);
            for (const auto anchor : {-1, 0, 2, 4}) {
                for (const auto repeated : {false, true}) {
                    AlignmentWindow window{};
                    window.alive = true;
                    window.seeds = {seed(0,400,10), seed(12,412,10), seed(12,412,10),
                                    seed(24,424,12), seed(36,436,14)};
                    for (auto& piece : window.seeds) {
                        piece.anchor = false;
                        piece.repeat_count = repeated ? 2 : 1;
                    }
                    if (anchor >= 0) window.last_anchor = anchor;
                    WindowBatch windows{view.generation, {window}, {}};
                    CandidateSet a,b;
                    checked(star_single->stitchSingle(input.mapping, windows, view, config, score, *sw, a));
                    checked(krinon_single->stitchSingle(input.mapping, windows, view, config, score, *kw, b));
                    if (snapshot(a) != snapshot(b))
                        throw std::runtime_error("cell-order convergence/anchor candidate order differs");
                    compareSelection(input.mapping.view(), a, b, options.outFilterMultimapScoreRange);
                    ++cases;
                }
            }
        }
        // Multiple windows exercise the global threshold and both pieces of
        // cross-window state: candidate capacity and per-mate best scores.
        auto scores = score;
        scores.scoreGenomicLengthLog2scale = 0;
        common.alignTranscriptsPerWindowNmax = 3;
        common.alignTranscriptsPerReadNmax = 10000;
        common.alignSoftClipAtReferenceEnds = true;
        const auto make_window = [](unsigned id, std::vector<WindowSeed> seeds) {
            AlignmentWindow window{};
            window.id = WindowId{id}; window.alive = true; window.seeds = std::move(seeds);
            return window;
        };
        auto single_read = prepareSingleFastq("@windows", text.substr(100, 60), std::string(60, 'I'), 0);
        const auto strong = make_window(0, {seed(0, 100, 60)});
        const auto weak = make_window(1, {seed(30, 2999, 1)});
        auto last = strong; last.id = WindowId{2};
        const auto weak_bound = krinon_stitch::windowScoreBound(*reference, single_read.mapping.view(), weak, 2);
        auto spliced_read = prepareSingleFastq("@reward", text.substr(100,20) + text.substr(180,30), std::string(50,'I'), 0);
        auto junction_window = make_window(0, {seed(0,100,20), seed(20,180,30)});
        for (auto& piece : junction_window.seeds) piece.sjdb = JunctionId{0};
        for (const auto reward : {0, 2, 12}) {
            auto scoring = scores; scoring.sjdbScore = reward;
            SingleStitchConfig config{common, {false, false}};
            auto workspace = checked(star_single->createWorkspace(config, scoring, view, limits, {}));
            CandidateSet candidates;
            checked(star_single->stitchSingle(spliced_read.mapping, {view.generation,{junction_window},{}},
                view, config, scoring, *workspace, candidates));
            checkBound(*reference, spliced_read.mapping.view(), junction_window, scoring, candidates);
            if (!candidates.best || candidates.candidates[candidates.best->value].metrics.score != 50 + reward)
                throw std::runtime_error("annotated-junction reward fixture did not exercise positive scoring");
            ++cases;
        }
        for (unsigned mode = 0; mode < 6; ++mode) {
            auto options = common;
            auto scoring = scores;
            options.outFilterMultimapScoreRange = mode == 1 ? 60 - weak_bound.maximum : 1;
            if (mode == 2) { options.alignTranscriptsPerWindowNmax = 1; options.alignTranscriptsPerReadNmax = 3; }
            if (mode == 3) scoring.scoreGap = 1;
            if (mode == 4) scoring.scoreGenomicLengthLog2scale = 0.25;
            SingleStitchConfig config{options, {false, false}};
            auto sw = checked(star_single->createWorkspace(config, scoring, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(config, scoring, view, limits, {}));
            WindowBatch windows{view.generation, {strong, weak, last}, {}};
            if (mode == 5) std::swap(windows.windows[0], windows.windows[1]);
            CandidateSet a,b;
            checked(star_single->stitchSingle(single_read.mapping, windows, view, config, scoring, *sw, a));
            checked(krinon_single->stitchSingle(single_read.mapping, windows, view, config, scoring, *kw, b));
            compareSelection(single_read.mapping.view(), a, b, options.outFilterMultimapScoreRange);
            if (mode == 0) {
                if (b.windows.size() != 2 || a.windows.size() != 3)
                    throw std::runtime_error("low-scoring single window was not pruned");
            } else if (snapshot(a) != snapshot(b))
                throw std::runtime_error("threshold/capacity/configuration exception changed candidates");
            ++cases;
        }
        auto paired_read = preparePairedFastq("@windows/1", text.substr(100,60), std::string(60,'I'),
            "@windows/2", reverseComplement(text.substr(260,60)), std::string(60,'I'), 0);
        const auto pair = make_window(0, {seed(0,100,60), seed(61,260,60,1)});
        const auto second_weak = make_window(2, {seed(91,2999,1,1)});
        for (unsigned mode = 0; mode < 2; ++mode) {
            PairedStitchConfig config{common, {}, 0, 0, false};
            auto sw = checked(star_pair->createWorkspace(config, scores, view, limits, {}));
            auto kw = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
            WindowBatch windows{view.generation, {mode == 0 ? pair : strong, weak, second_weak}, {}};
            CandidateSet a,b;
            checked(star_pair->stitchPair(paired_read.mapping, windows, view, config, scores, *sw, a));
            checked(krinon_pair->stitchPair(paired_read.mapping, windows, view, config, scores, *kw, b));
            compareSelection(paired_read.mapping.view(), a, b, common.outFilterMultimapScoreRange);
            if (a.windows.size() != 3 || b.windows.size() != (mode == 0 ? 1 : 2))
                throw std::runtime_error("paired score pruning lost the per-mate update");
            ++cases;
        }
        std::cout << cases << " exhaustive and multi-window comparisons agree; score bounds verified\n";
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
