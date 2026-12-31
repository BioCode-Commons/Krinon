#include "transition_oracle.hpp"
#include "../../stitching/krinon_stitch.hpp"
#include "../../stitching/krinon_state.hpp"
#include "../../stitching/single_stitch.hpp"
#include "../../stitching/paired_stitch.hpp"
#include "../../reference/genome.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../selection/star_select.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <thread>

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
std::size_t checkMergedStream(const ISingleStitcher& stitcher, const SingleMappingRead& input,
    const WindowBatch& windows, const ReferenceView& view, const SingleStitchConfig& config,
    const ScoreConfig& score, StageWorkspace& workspace, const CandidateSet& expected) {
    struct Capture final : ISingleWindowSink {
        CandidateSet set{};
        std::size_t width = 0;
        void accept(const AlignmentCandidate& c, std::size_t index, std::size_t count) override {
            if (!index) {
                if (!set.windows.empty() && set.windows.back().ordered.size() != width)
                    throw std::runtime_error("incomplete merged window");
                width = count;
                set.windows.push_back({c.window, {}});
            }
            if (set.windows.empty() || count != width || index >= count ||
                set.windows.back().ordered.size() != index || set.windows.back().window.value != c.window.value ||
                set.candidates.size() != c.id.value)
                throw std::runtime_error("duplicate or unordered merged emission");
            set.windows.back().ordered.push_back(c.id);
            set.candidates.push_back(c);
        }
    } sink;
    bool mapped = expected.windows.empty();
    checked(stitcher.stitchSingleTo(input, windows, view, config, score, workspace, sink, mapped));
    if (mapped != !expected.windows.empty() ||
        (!sink.set.windows.empty() && sink.set.windows.back().ordered.size() != sink.width))
        throw std::runtime_error("wrong merged stream completion");
    if (mapped) {
        sink.set.markers = expected.markers;
        sink.set.best = expected.best;
        if (snapshot(sink.set) != snapshot(expected))
            throw std::runtime_error("merged stream differs from retained candidates");
    }
    return sink.set.candidates.size();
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
    const auto diagnostics = [](const CandidateSet& set) {
        std::ostringstream out;
        out << set.markers.legacy_map_marker;
        for (const auto& d : set.markers.diagnostics)
            out << ':' << int(d.level) << ':' << int(d.stage) << ':' << d.source << ':'
                << d.line.value_or(UINT64_MAX) << ':' << d.code << ':' << d.message;
        return out.str();
    };
    if (diagnostics(a) != diagnostics(b))
        throw std::runtime_error("window pruning changed capacity/marker diagnostics");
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

std::uint64_t checkSharedExons(const std::string& text, const GenomeReferenceData& reference,
    const IPairedStitcher& stitcher, StitchCommonConfig common, const ScoreConfig& score,
    const CompatibilityLimits& limits) {
    common.alignTranscriptsPerWindowNmax = 10;
    const auto view = reference.view();
    std::uint64_t cases = 0;
    struct Example { unsigned left, right; int offset; unsigned protrusion = 0; };
    constexpr Example examples[]{
        {48,48,0}, {39,60,0}, {59,43,16},             // same start or end
        {31,45,18}, {31,45,19}, {31,45,31},           // spans 63, 64 and touching
        {60,3,57}, {60,4,56}, {60,5,55},              // below, at and above the single limit
        {39,16,47}, {39,16,48}, {31,24,999}, {31,24,1000}, // gaps with spans 63, 64, 1023, 1024
        {31,45,32}, {51,40,10}, {51,40,10,1},         // disjoint and contained
        {31,45,-1}, {31,45,-1,1}, {31,45,-45,45}      // protrusion and reversed order
    };
    for (const bool reverse : {false, true})
    for (const auto [left, right, offset, protrusion] : examples) {
        auto r1 = text.substr(720, left);
        auto r2 = reverseComplement(text.substr(720 + offset, right));
        if (reverse) {
            r1 = reverseComplement(text.substr(720 + offset, right));
            r2 = text.substr(720, left);
        }
        auto input = preparePairedFastq("@shared/1", r1, std::string(r1.size(), 'I'),
            "@shared/2", r2, std::string(r2.size(), 'I'), cases);
        AlignmentWindow window{};
        window.alive = true;
        window.orientation = reverse ? Orientation::Reverse : Orientation::Forward;
        window.seeds = {seed(0, 720, left, reverse), seed(left + 1, 720 + offset, right, !reverse)};
        window.seeds[reverse].repeat_count = 3;
        window.seeds[0].anchor = window.seeds[1].anchor = false;
        window.last_anchor = reverse ? 0 : 1;
        const PairedStitchConfig config{common, {}, 0, protrusion, false, false, true};
        const auto check = [&](const AlignmentWindow& w, const PairedStitchConfig& cfg,
                               const ScoreConfig& scoring, bool full = false) {
            const WindowBatch windows{view.generation, {w}, {}};
            auto workspace = checked(stitcher.createWorkspace(cfg, scoring, view, limits, {}));
            CandidateSet actual, oracle;
            checked(stitcher.stitchPair(input.mapping, windows, view, cfg, scoring, *workspace, actual));
            krinon_stitch::Settings settings{cfg.common, scoring, cfg.force_end_extension,
                cfg.alignMatesGapMax, cfg.protrusion_bases_max};
            settings.join_collinear_seeds = cfg.join_collinear_seeds;
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), windows, view,
                reference, settings, oracle));
            compareSelection(input.mapping.view(), oracle, actual, cfg.common.outFilterMultimapScoreRange);
            if (!cfg.selected_alignments_only && snapshot(oracle) != snapshot(actual))
                throw std::runtime_error("complete paired stream changed for consecutive exon blocks");
            if (full) {
                if (!actual.best) throw std::runtime_error("missing shared exon");
                const auto& c = actual.candidates[actual.best->value];
                const auto span = unsigned(offset) + right;
                const int penalty = span < 64 ? 1 : span < 1024 ? 2 : 3;
                if (c.genome_length != span || c.metrics.score != Score(left + right) - penalty ||
                    c.metrics.matches != left + right || c.metrics.unique_seeds != 1 || c.metrics.anchor_seeds != 1 ||
                    c.blocks.size() != 2 || c.boundaries.size() != 1 || c.boundaries[0].kind != BoundaryKind::MateGap)
                    throw std::runtime_error("shared exon lost mate projection, span penalty or seed credits");
            }
            ++cases;
        };
        check(window, config, score, offset >= 0 && unsigned(offset) + right >= left);
        if (offset > int(left)) {
            const auto gap = unsigned(offset) - left;
            auto bounded = config;
            bounded.alignMatesGapMax = gap + 1;
            check(window, bounded, score, true);
            bounded.alignMatesGapMax = gap;
            check(window, bounded, score, true);
            if (gap > 1) {
                bounded.alignMatesGapMax = gap - 1;
                check(window, bounded, score); // The exhaustive search must reject the pair.
            }
        }
        if (offset != 19) continue;
        auto fallback = config;
        fallback.selected_alignments_only = false;
        check(window, fallback, score);
        fallback = config;
        fallback.force_end_extension[1][1] = true;
        check(window, fallback, score);
        fallback = config;
        fallback.common.alignSoftClipAtReferenceEnds = false;
        check(window, fallback, score);
        auto unpenalized = score;
        unpenalized.scoreGenomicLengthLog2scale = 0;
        check(window, config, unpenalized);
        auto annotated = window;
        annotated.seeds[1].sjdb = JunctionId{0};
        check(annotated, config, score);
        --window.seeds[0].length;
        check(window, config, score);
    }
    return cases;
}
}

int main() {
    try {
        std::mt19937 random(271111);
        std::string text(3000, 'A');
        for (auto& base : text) base = "ACGT"[random() % 4];
        text.replace(120, 2, "GT"); text.replace(178, 2, "AG");
        text.replace(700, 300, std::string(300, 'A'));
        text.replace(1020, 2, "GT"); text.replace(1098, 2, "AG");
        text.replace(1120, 2, "CT"); text.replace(1198, 2, "AC");
        // The GT/AG split lies eight bases beyond the short tail's reach. Merging a preceding exon
        // makes the same seed pair stitchable.
        text.replace(1610, 40, std::string(40, 'A'));
        text.replace(1620, 4, "AGGT");
        text.replace(1690, 30, std::string(30, 'A'));
        text.replace(1688, 2, "CC");
        text.replace(1690, 10, text.substr(1620, 10));
        // Disjoint paired loci: a weak pair initially covers the best single
        // mate at the first locus, then loses the final paired score range.
        text.replace(2000, 300, std::string(300, 'T'));
        text.replace(2000, 20, std::string(20, 'A'));
        text.replace(2040, 10, std::string(10, 'C'));
        text.replace(2100, 20, std::string(20, 'A'));
        text.replace(2140, 20, std::string(20, 'C'));
        text.replace(2400, 42, std::string(20, 'A') + "GG" + std::string(20, 'C'));
        text.replace(2500, 22, std::string(20, 'A') + "CT");
        auto bases = std::make_shared<std::vector<BaseCode>>(4096, BaseCode::GenomePadding);
        for (unsigned i = 0; i < text.size(); ++i) (*bases)[i] = static_cast<BaseCode>(std::string_view("ACGT").find(text[i]));
        auto storage = std::make_shared<GenomeStorage>();
        storage->metadata = {{{ChromosomeId{0}, "chr", GenomeOffset{0}, text.size()}}, GenomeOffset{4096}, "dp-test"};
        storage->sequence_storage = bases; storage->forward = *bases;
        std::vector<SjdbEntry> junctions{{{0}, {{120}, {180}}, {{120}, {180}}, Strand::Plus, Motif::GT_AG, 0, 0, {104}, {180}}};
        junctions.push_back({{1}, {{1400}, {1450}}, {{1400}, {1450}}, Strand::Plus, Motif::Noncanonical, 2, 3, {1384}, {1450}});
        auto reference = std::make_shared<GenomeReferenceData>(storage, junctions, std::vector<BaseCode>{}, 16);
        const auto view = reference->view();
        const auto star_single = checked(makeStarSingleStitcher(reference));
        {
            std::vector<SjdbEntry> entries(513);
            for (std::size_t i = 0; i < entries.size(); ++i) {
                const auto first = (std::uint64_t(i) << 30) + i * 17;
                entries[i].lookup_intron = {GenomeOffset{first}, GenomeOffset{first + i + 1}};
            }
            const krinon_stitch::JunctionFilter filter(entries);
            for (const auto& entry : entries)
                if (!filter.mayContain(entry.lookup_intron.begin.value, entry.lookup_intron.end.value - 1))
                    throw std::runtime_error("junction filter lost an annotated intron");
            for (const auto& entry : entries) {
                const auto start = entry.lookup_intron.begin.value;
                for (unsigned offset = 0; offset <= 150; ++offset) {
                    if (start >= offset && !filter.possibleStart(7, start - offset + 7, 150))
                        throw std::runtime_error("junction start group excluded a valid split");
                }
            }
            if (krinon_stitch::JunctionFilter({}).mayContain(0, 1))
                throw std::runtime_error("empty junction filter matched a coordinate");
        }
        const auto krinon_single = checked(makeKrinonSingleStitcher(reference));
        const auto merged_single = checked(makeKrinonMergedStitcher(reference));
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
        std::uint64_t cases = checkSharedExons(text, *reference, *krinon_pair, common, score, limits);
        std::uint64_t legacy_differences = 0;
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
        examples.push_back({text.substr(1000,20)+text.substr(1100,20)+text.substr(1200,20),
            {seed(0,1000,20),seed(20,1100,20),seed(40,1200,20)}});
        examples.push_back({text.substr(1380,20)+text.substr(1450,30), {seed(0,1380,20),seed(20,1450,30)}});
        for (auto& piece : examples.back().seeds) piece.sjdb = JunctionId{1};
        // Shared starts and ends retain distinct edge/path scoring metadata.
        // The last two sources have the same end but different annotation IDs.
        examples.push_back({text.substr(100,20)+text.substr(180,30),
            {seed(0,100,12),seed(0,100,20),seed(8,108,12),seed(10,110,10),seed(20,180,12),seed(32,192,18)}});
        examples.back().seeds[2].repeat_count = 2;
        examples.back().seeds[2].anchor = false;
        examples.back().seeds[3].sjdb = JunctionId{0};
        for (unsigned mode = 0; mode < 8; ++mode) {
            common.outFilterIntronMotifs = mode % 3 == 0 ? "None" :
                mode % 3 == 1 ? "RemoveNoncanonical" : "RemoveNoncanonicalUnannotated";
            common.outFilterIntronStrands = mode & 1 ? "None" : "RemoveInconsistentStrands";
            common.outSAMstrandField = mode & 2 ? "intronMotif" : "None";
            common.alignTranscriptsPerWindowNmax = mode % 3 + 1;
            common.insertion_flush_right = mode & 1;
            common.alignSoftClipAtReferenceEnds = !(mode & 2);
            SingleStitchConfig single{common, {bool(mode & 4), bool(mode & 4)}};
            PairedStitchConfig paired{common, {{{bool(mode & 4), false}, {false, bool(mode & 4)}}}, mode & 2 ? 40ULL : 0ULL, 0, false};
            auto sw = checked(star_single->createWorkspace(single, score, view, limits, {}));
            auto mw = checked(merged_single->createWorkspace(single, score, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(single, score, view, limits, {}));
            auto sp = checked(star_pair->createWorkspace(paired, score, view, limits, {}));
            auto kp = checked(krinon_pair->createWorkspace(paired, score, view, limits, {}));
            auto short_read = paired;
            short_read.join_collinear_seeds = false;
            auto short_workspace = checked(krinon_pair->createWorkspace(short_read, score, view, limits, {}));
            krinon_stitch::Settings short_settings{paired.common, score, paired.force_end_extension,
                paired.alignMatesGapMax, paired.protrusion_bases_max};
            short_settings.join_collinear_seeds = false;
            auto chim = short_read;
            chim.common.chimeric = true;
            auto chim_settings = short_settings;
            chim_settings.common = chim.common;
            auto chim_workspace = checked(krinon_pair->createWorkspace(chim, score, view, limits, {}));
            auto selected_config = short_read;
            selected_config.selected_alignments_only = true;
            auto selected_workspace = checked(krinon_pair->createWorkspace(selected_config, score, view, limits, {}));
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
                    CandidateSet merged;
                    checked(merged_single->stitchSingle(input, windows, view, single, score, *mw, merged));
                    checkMergedStream(*merged_single, input, windows, view, single, score, *mw, a);
                    if (snapshot(a) != snapshot(merged))
                        throw std::runtime_error("merged STAR stream mode=" + std::to_string(mode) +
                            " example=" + std::to_string(example) + " mask=" + std::to_string(mask) +
                            "\n" + snapshot(a) + "\n" + snapshot(merged));
                    checked(krinon_single->stitchSingle(input, windows, view, single, score, *kw, b));
                    checkBound(*reference, input.view(), window, score, a);
                    checkBound(*reference, input.view(), window, score, b);
                    verifyTransitions(*reference, input.view(), window,
                        {single.common, score, {single.force_end_extension, {false, false}}});
                    if (mask + 1 == (1u << data.seeds.size()))
                        verifyTailDomains(*reference, input.view(), window,
                            {single.common, score, {single.force_end_extension, {false, false}}});
                    CandidateSet oracle;
                    checked(krinon_stitch::exhaustiveReference(input.view(), windows, view, *reference,
                        {single.common, score, {single.force_end_extension, {false, false}}}, oracle));
                    legacy_differences += snapshot(a) != snapshot(b);
                    a = std::move(oracle);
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
                checkBound(*reference, input.view(), window, score, b);
                verifyTransitions(*reference, input.view(), window,
                    {paired.common, score, paired.force_end_extension, paired.alignMatesGapMax, paired.protrusion_bases_max});
                CandidateSet oracle;
                checked(krinon_stitch::exhaustiveReference(input.view(), windows, view, *reference,
                    {paired.common, score, paired.force_end_extension, paired.alignMatesGapMax, paired.protrusion_bases_max}, oracle));
                legacy_differences += snapshot(a) != snapshot(b);
                a = std::move(oracle);
                if (snapshot(a)!=snapshot(b)) throw std::runtime_error("PE mode="+std::to_string(mode)+" trial="+std::to_string(trial)+"\n"+snapshot(a)+"\n"+snapshot(b));
                ++cases;
                verifyTransitions(*reference, input.view(), window, short_settings);
                checked(krinon_pair->stitchPair(input, windows, view, short_read, score, *short_workspace, b));
                checked(krinon_stitch::exhaustiveReference(input.view(), windows, view, *reference, short_settings, oracle));
                if (snapshot(oracle) != snapshot(b))
                    throw std::runtime_error("paired short-read search differs from exhaustive enumeration");
                ++cases;
                checked(krinon_pair->stitchPair(input, windows, view, selected_config, score, *selected_workspace, b));
                compareSelection(input.view(), oracle, b, common.outFilterMultimapScoreRange);
                ++cases;
                checked(krinon_pair->stitchPair(input, windows, view, chim, score, *chim_workspace, b));
                checked(krinon_stitch::exhaustiveReference(input.view(), windows, view, *reference, chim_settings, oracle));
                if (snapshot(oracle) != snapshot(b))
                    throw std::runtime_error("indexed chimeric candidates changed traversal order");
                ++cases;
            }
        }
        // A repetitive pair fills the cap with equal-score alternatives.
        // Two windows exercise reuse after removals and replacement at capacity.
        {
            auto input = preparePairedFastq("@repeat/1", std::string(60, 'A'), std::string(60, 'I'),
                "@repeat/2", std::string(60, 'T'), std::string(60, 'I'), cases);
            AlignmentWindow window{};
            window.alive = true;
            for (unsigned i = 0; i < 12; ++i) window.seeds.push_back(seed(0, 710 + i, 60));
            for (unsigned i = 0; i < 12; ++i) window.seeds.push_back(seed(61, 810 + i, 60, 1));
            AlignmentWindow later{};
            later.alive = true;
            later.id = WindowId{1};
            later.seeds.push_back(seed(0, 739, 60));
            const WindowBatch batch{view.generation, {window, later}, {}};
            for (auto limit : {1u, 3u, 32u, 100u}) {
                PairedStitchConfig cfg{common, {}, 0, 0, false, false};
                cfg.common.chimeric = true;
                cfg.common.alignTranscriptsPerWindowNmax = limit;
                cfg.common.alignTranscriptsPerReadNmax = 10000;
                krinon_stitch::Settings full{cfg.common, score};
                full.join_collinear_seeds = false;
                CandidateSet expected;
                checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference, full, expected));
                if (!expected.best || expected.candidates.size() != limit + 1)
                    throw std::runtime_error("chimeric retention fixture did not fill the window");
                const int gap = int(input.mapping.view().budget.biological_bases) -
                    expected.candidates[expected.best->value].metrics.score;
                for (int drop : {0, gap, gap + 1, 20}) {
                    cfg.common.chimeric_min_drop = drop;
                    auto work = checked(krinon_pair->createWorkspace(cfg, score, view, limits, {}));
                    CandidateSet actual;
                    checked(krinon_pair->stitchPair(input.mapping, batch, view, cfg, score, *work, actual));
                    if (drop <= gap && snapshot(actual) != snapshot(expected))
                        throw std::runtime_error("chimeric score cutoff lost an eligible segment");
                    compareSelection(input.mapping.view(), expected, actual, cfg.common.outFilterMultimapScoreRange);
                    ++cases;
                }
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
                    CandidateSet oracle;
                    checked(krinon_stitch::exhaustiveReference(input.mapping.view(), windows, view, *reference,
                        {config.common, score, {config.force_end_extension, {false, false}}}, oracle));
                    legacy_differences += snapshot(a) != snapshot(b);
                    a = std::move(oracle);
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
        // A weak early hit survives a later high score. A weak singleton
        // in the next window must also survive for the pair's rescoring.
        // Under the tight read cap these three hits stop the third window.
        for (const auto n : {4u, 6u, 64u, 65u})
        for (const auto limit : {5u, 100u})
        for (const bool reverse : {false, true}) for (const bool revert : {false, true}) {
            auto raw = prepareSingleFastq("@merged", std::string(60, reverse != revert ? 'T' : 'A'),
                std::string(60, 'I'), cases).mapping.view();
            raw.revert_strand = revert;
            raw.budget.mismatch_limit = 0;
            const auto input = SingleMappingRead::fromPrepared(std::move(raw));
            auto config = SingleStitchConfig{common, {}, false};
            config.common.alignTranscriptsPerReadNmax = limit;
            config.common.alignTranscriptsPerWindowNmax = 2;
            config.common.outFilterMultimapScoreRange = 1;
            auto sw = checked(star_single->createWorkspace(config, scores, view, limits, {}));
            auto mw = checked(merged_single->createWorkspace(config, scores, view, limits, {}));
            auto ties = make_window(2, {seed(0,720,60), seed(0,730,60), seed(0,740,60), seed(0,720,60)});
            ties.seeds.back().repeat_count = 2;
            while (ties.seeds.size() < n) ties.seeds.push_back(seed(0, 760 + ties.seeds.size(), 60));
            WindowBatch batch{view.generation, {
                make_window(0, {seed(0,2000,20), seed(0,720,60)}),
                make_window(1, {seed(0,2100,20)}), ties}, {}};
            for (auto& w : batch.windows) w.orientation = reverse ? Orientation::Reverse : Orientation::Forward;
            CandidateSet star, merged;
            checked(star_single->stitchSingle(input, batch, view, config, scores, *sw, star));
            checked(merged_single->stitchSingle(input, batch, view, config, scores, *mw, merged));
            checkMergedStream(*merged_single, input, batch, view, config, scores, *mw, star);
            checkMergedStream(*star_single, input, batch, view, config, scores, *sw, star);
            if (snapshot(star) != snapshot(merged) || merged.candidates.size() != (limit == 5 ? 3u : 5u) ||
                merged.candidates[1].metrics.score != 20 || merged.candidates[2].metrics.score != 20 ||
                (limit != 5 && (merged.candidates[3].genome_start.value != 730 ||
                               merged.candidates[4].metrics.unique_seeds != 0)))
                throw std::runtime_error("merged arrival, tie replacement or capacity differs from STAR");
            compareSelection(input.view(), star, merged, config.common.outFilterMultimapScoreRange);
            ++cases;
        }
        // A zero-scoring first window can still contribute after a later
        // positive result. Discard provisional emissions if all scores are zero.
        {
            auto raw = prepareSingleFastq("@zero", std::string(60, 'A'), std::string(60, 'I'), cases).mapping.view();
            raw.budget.mismatch_limit = 0;
            const auto input = SingleMappingRead::fromPrepared(std::move(raw));
            const SingleStitchConfig config{common, {}, false};
            auto penalty = scores;
            penalty.scoreGenomicLengthLog2scale = -8;
            auto sw = checked(star_single->createWorkspace(config, penalty, view, limits, {}));
            auto mw = checked(merged_single->createWorkspace(config, penalty, view, limits, {}));
            for (const unsigned n : {0u, 1u, 2u, 1u}) {
                WindowBatch batch{view.generation, {make_window(0, {seed(0,2000,20)}),
                                                  make_window(1, {seed(0,720,60)})}, {}};
                batch.windows.resize(n);
                CandidateSet star;
                checked(star_single->stitchSingle(input, batch, view, config, penalty, *sw, star));
                if (star.windows.size() != (n == 2 ? 2u : 0u) ||
                    checkMergedStream(*merged_single, input, batch, view, config, penalty, *mw, star) != n)
                    throw std::runtime_error("lost a provisional zero-score window or failed to reset");
                ++cases;
            }
        }
        // The combined read exceeds 256 bases, but either mate fits the
        // two-group junction test. Only the second mate has a predecessor.
        {
            using namespace krinon_stitch;
            auto prepared = preparePairedFastq("@bonus/1", std::string(150, 'A'), std::string(150, 'I'),
                "@bonus/2", std::string(109, 'T'), std::string(109, 'I'), 0);
            auto read = prepared.mapping.view();
            const JunctionFilter empty({});
            const std::vector<SjdbEntry> starts{
                {{0}, {{800}, {860}}, {{800}, {860}}, Strand::Plus, Motif::GT_AG, 0, 0, {784}, {860}}};
            const JunctionFilter possible(starts);
            for (const auto orientation : {Orientation::Forward, Orientation::Reverse})
            for (const bool revert : {false, true}) {
                read.revert_strand = revert;
                const unsigned a = (orientation == Orientation::Reverse) != revert, b = a ^ 1;
                const auto l = read.mates[a].clipped_length, r = read.mates[b].clipped_length;
                const auto offset = l + 1;
                auto w = make_window(0, {seed(0, 720, l, a), seed(offset, 720, r, b)});
                w.orientation = orientation;
                for (unsigned n : {2u, 3u, 19u, 20u, 21u, 24u}) {
                    w.seeds.resize(n, seed(offset, 720, r, b));
                    const auto bound = windowScoreBound(*reference, read, w, 2);
                    auto expected = 259 + 2 * (std::min(n, 20u) - 2);
#ifdef KRINON_KEEP_MATE_GAP_BONUS
                    expected += 2;
#endif
                    if (bound.maximum != expected || bound.mates[a] != std::int64_t(l) ||
                        bound.mates[b] != std::int64_t(r + 2 * std::min(n - 2, 19u)))
                        throw std::runtime_error("paired reward cap altered a single-mate limit");
                    ++cases;
                }
                w.seeds.resize(3);
                w.seeds[1] = seed(offset, 720, 80, b);
                w.seeds[2] = seed(offset + 80, 860, r - 80, b);
                const auto reaches = [&](const JunctionFilter* filter, std::int64_t threshold) {
                    return pairedWindowScoreBound(*reference, read, w, 2, threshold, nullptr, filter).maximum
                        >= threshold;
                };
                if (!reaches(&possible, 261) || !reaches(nullptr, 261) || !reaches(&empty, 259))
                    throw std::runtime_error("mate-relative start, missing filter or threshold equality lost");
#ifndef KRINON_KEEP_PAIRED_START_BONUS
                if (reaches(&empty, 260))
                    throw std::runtime_error("an impossible splice still earned a reward");
#endif
                w.seeds[1].sjdb = JunctionId{0};
                if (!reaches(&empty, 260))
                    throw std::runtime_error("synthetic splice lost the annotation reward");
                w.seeds[1].sjdb = {};
                w.seeds.erase(w.seeds.begin());
                std::array<Score,2> limits{};
                limits[b] = static_cast<Score>(r - 1);
                if (pairedWindowScoreBound(*reference, read, w, 2, r + 2, &limits, &empty).maximum < std::int64_t(r))
                    throw std::runtime_error("one-mate window could still improve its mate score");
                ++cases;
            }
        }

        // 6, 7 and 8 collinear pieces have 63, 127 and 255 possible chains.
        // Compare both sides of the direct enumeration limit with an oracle.
        for (const unsigned pieces : {6u, 7u, 8u}) {
            auto input = prepareSingleFastq("@chains", text.substr(400, 60), std::string(60, 'I'), 0);
            SingleStitchConfig config{common, {false, false}};
            auto kw = checked(krinon_single->createWorkspace(config, scores, view, limits, {}));
            auto window = make_window(0, {});
            for (unsigned i = 0; i < pieces; ++i)
                window.seeds.push_back(seed(7 * i, 400 + 7 * i, 6));
            for (bool anchored : {false, true}) {
                if (anchored) {
                    for (auto& part : window.seeds) part.anchor = false;
                    window.last_anchor = 3;
                    window.seeds[3].anchor = true;
                }
                const WindowBatch batch{view.generation, {window}, {}};
                CandidateSet actual, oracle;
                checked(krinon_single->stitchSingle(input.mapping, batch, view, config, scores, *kw, actual));
                checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference,
                    {common, scores}, oracle));
                if (snapshot(actual) != snapshot(oracle))
                    throw std::runtime_error("collinear chain enumeration disagrees with exhaustive search");
                ++cases;
            }
        }
        // A two-base deletion costs six points. The two-block alignment
        // therefore ties the longer seed alone when the other seed has length six.
        // Five duplicate left seeds plus the right seed exercise the
        // successor masks. The diagnostic mode forces the graph solver.
        {
            SingleStitchConfig config{common, {false, false}};
            auto sw = checked(star_single->createWorkspace(config, scores, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(config, scores, view, limits, {}));
            for (const unsigned left : {6u, 20u}) for (const unsigned copies : {1u, 2u, 5u, 63u, 64u}) {
                const auto right = 26 - left;
                const auto sequence = std::string(left, 'A') + std::string(right, 'C');
                auto input = prepareSingleFastq("@covered-tie", sequence, std::string(26, 'I'), 0);
                auto raw = input.mapping.view();
                raw.budget.mismatch_limit = 0;
                const auto read = SingleMappingRead::fromPrepared(std::move(raw));
                auto window = make_window(0, {seed(0, 2420 - left, left)});
                window.seeds.resize(copies, window.seeds.front());
                window.seeds.push_back(seed(left, 2422, right));
                const WindowBatch batch{view.generation, {window}, {}};
                CandidateSet star, actual, oracle;
                checked(star_single->stitchSingle(read, batch, view, config, scores, *sw, star));
                checked(krinon_single->stitchSingle(read, batch, view, config, scores, *kw, actual));
                checked(krinon_stitch::exhaustiveReference(read.view(), batch, view, *reference,
                    {common, scores}, oracle));
                if (star.candidates.size() != 2 || star.candidates[0].metrics.score != 20 ||
                    star.candidates[1].metrics.score != 20 || star.candidates[0].blocks.size() != 1 ||
                    star.candidates[1].blocks.size() != 2)
                    throw std::runtime_error("expected a clipped and a gapped alignment tied at 20");
                if (snapshot(actual) != snapshot(star) || snapshot(oracle) != snapshot(star))
                    throw std::runtime_error("covered single-end tie differs from STAR\n" +
                        snapshot(star) + "\n" + snapshot(actual) + "\n" + snapshot(oracle));
                ++cases;
            }
        }
        // [0,last] scores 19 before [0] scores 20. A later copy of the
        // gapped alignment covers and removes [0] only within the score range.
        // The middle seeds cannot finish alone because the last anchor is required.
        for (const Score range : {0, 1}) {
            SingleStitchConfig config{common, {}, false};
            config.common.outFilterMultimapScoreRange = range;
            auto sw = checked(star_single->createWorkspace(config, scores, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(config, scores, view, limits, {}));
            auto raw = prepareSingleFastq("@covered-lower", std::string(20, 'A') + std::string(5, 'C'),
                                          std::string(25, 'I'), 0).mapping.view();
            raw.budget.mismatch_limit = 0;
            const auto read = SingleMappingRead::fromPrepared(std::move(raw));
            // Without a middle seed the earlier gapped path cannot remove [0].
            // All left seeds share an endpoint, giving at most 127 chains.
            for (const auto copies : {0u, 1u, 4u, 62u}) {
                auto window = make_window(0, {seed(0, 2400, 20)});
                auto middle = seed(10, 2410, 10);
                middle.anchor = false;
                window.seeds.resize(copies + 1, middle);
                window.last_anchor = window.seeds.size();
                window.seeds.push_back(seed(20, 2422, 5));
                const WindowBatch batch{view.generation, {window}, {}};
                CandidateSet star, actual;
                checked(star_single->stitchSingle(read, batch, view, config, scores, *sw, star));
                checked(krinon_single->stitchSingle(read, batch, view, config, scores, *kw, actual));
                const auto expected = range && copies ? 19 : 20;
                if (!star.best || star.candidates[star.best->value].metrics.score != expected ||
                    (range && (star.candidates.size() != (copies ? 1u : 2u) || snapshot(actual) != snapshot(star))))
                    throw std::runtime_error("lower-scoring covering path differs from STAR\n" +
                        snapshot(star) + "\n" + snapshot(actual));
                compareSelection(read.view(), star, actual, range);
                ++cases;

                // With a separate 21-point hit, the removed 20-point hit would
                // be selected but its 19-point replacement falls outside the range.
                if (range != 1 || copies != 1) continue;
                const auto primary = make_window(1, {seed(0, 2500, 21)});
                WindowBatch pair{view.generation, {window, primary}, {}};
                for (const bool primary_first : {false, true}) {
                    if (primary_first) std::swap(pair.windows[0], pair.windows[1]);
                    checked(star_single->stitchSingle(read, pair, view, config, scores, *sw, star));
                    checked(krinon_single->stitchSingle(read, pair, view, config, scores, *kw, actual));
                    if (!star.best || star.candidates.size() != 2 ||
                        star.candidates[star.best->value].metrics.score != 21 ||
                        star.candidates[primary_first ? 1 : 0].metrics.score != 19)
                        throw std::runtime_error("expected only the 21-point hit within selection range");
                    compareSelection(read.view(), star, actual, range);
                    ++cases;
                }
            }
        }
        // Mate one adds 15 points to the 20 vs 19 conflict above. Only
        // the clipped path's original seed and the final seed are anchors.
        // Later copies can complete the gapped pair but cannot restore the clip.
        for (const bool selected : {false, true}) {
            PairedStitchConfig config{common, {}, 300, 0, false, false, selected};
            auto sw = checked(star_pair->createWorkspace(config, scores, view, limits, {}));
            auto kw = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
            auto raw = preparePairedFastq("@covered-pair/1", std::string(15, 'T'), std::string(15, 'I'),
                "@covered-pair/2", std::string(5, 'G') + std::string(20, 'T'), std::string(25, 'I'), 0).mapping.view();
            raw.budget.mismatch_limit = 0;
            const auto read = PairedMappingRead::fromPrepared(std::move(raw));
            for (const auto copies : {0u, 1u, 7u}) {
                auto window = make_window(0, {seed(0, 2220, 15), seed(16, 2400, 20, 1)});
                window.seeds.front().anchor = false;
                // Seven increasing ends would exceed 128 chains if same-mate
                // collinear joins were counted in the replay bound.
                for (unsigned i = 0; i < copies; ++i) {
                    auto middle = seed(26, 2410, 4 + i, 1);
                    middle.anchor = false;
                    window.seeds.push_back(middle);
                }
                window.last_anchor = window.seeds.size();
                window.seeds.push_back(seed(36, 2422, 5, 1));
                const auto check = [&](const WindowBatch& batch, Score expected, bool singles = false) {
                    CandidateSet star, actual;
                    checked(star_pair->stitchPair(read, batch, view, config, scores, *sw, star));
                    checked(krinon_pair->stitchPair(read, batch, view, config, scores, *kw, actual));
                    if (!star.best || star.candidates[star.best->value].metrics.score != expected ||
                        (singles && (star.candidates.size() != 3 || star.candidates[1].single_mate != MateId::Second ||
                                     star.candidates[2].single_mate != MateId::First)) ||
                        (!selected && snapshot(actual) != snapshot(star)))
                        throw std::runtime_error("paired lower-scoring cover differs from STAR\n" +
                            snapshot(star) + "\n" + snapshot(actual));
                    compareSelection(read.view(), star, actual, config.common.outFilterMultimapScoreRange);
                    ++cases;
                };
                check({view.generation, {window}, {}}, copies ? 34 : 35);
                if (copies == 0) continue;

                // A 36-point primary makes the removed 35-point pair the
                // only potential secondary. The replacement scores 34.
                const auto primary = make_window(1, {seed(0, 2220, 15), seed(16, 2500, 21, 1)});
                check({view.generation, {window, primary}, {}}, 36);
                check({view.generation, {primary, window}, {}}, 36);
                if (copies != 1) continue;

                // Neither new locus can pair. Both single-mate scores must
                // remain eligible against their own thresholds during replay.
                window.seeds.insert(window.seeds.begin() + 1, seed(0, 2050, 15));
                window.seeds.insert(window.seeds.begin() + 3, seed(16, 2000, 20, 1));
                window.last_anchor = window.seeds.size() - 1;
                check({view.generation, {window}, {}}, 34, true);
            }
        }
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
        // Exercise the dynamic SE capacity proof against an unpruned oracle.
        // These windows each have one candidate, below the configured maximum.
        {
            struct Capture {
                std::optional<std::string> previous;
                std::ostringstream output;
                std::streambuf* buffer;
                Capture() {
                    if (const auto* value = std::getenv("KRINON_STITCH_GRAPH_STATS")) previous = value;
                    setenv("KRINON_STITCH_GRAPH_STATS", "1", 1);
                    buffer = std::cerr.rdbuf(output.rdbuf());
                }
                ~Capture() {
                    std::cerr.rdbuf(buffer);
                    if (previous) setenv("KRINON_STITCH_GRAPH_STATS", previous->c_str(), 1);
                    else unsetenv("KRINON_STITCH_GRAPH_STATS");
                }
                std::uint64_t count(const std::string& name) const {
                    const auto log = output.str();
                    const auto start = log.find(" " + name + "=");
                    if (start == std::string::npos) throw std::runtime_error("missing pruning diagnostic: " + name);
                    return std::stoull(log.substr(start + name.size() + 2));
                }
            };
            auto options = common;
            options.alignTranscriptsPerWindowNmax = 3;
            options.alignTranscriptsPerReadNmax = 10;
            auto dead = weak; dead.alive = false;
            auto empty = weak; empty.seeds.clear();
            const auto check = [&](std::vector<AlignmentWindow> list, StitchCommonConfig config,
                                   ScoreConfig scoring, std::array<unsigned,4> expected) {
                for (unsigned i = 0; i < list.size(); ++i) list[i].id = WindowId{i};
                WindowBatch batch{view.generation, std::move(list), {}};
                SingleStitchConfig single_config{config, {false, false}};
                CandidateSet actual, oracle;
                checked(krinon_stitch::exhaustiveReference(single_read.mapping.view(), batch, view,
                    *reference, {config, scoring}, oracle));
                Capture capture;
                auto workspace = checked(krinon_single->createWorkspace(single_config, scoring, view, limits, {}));
                checked(krinon_single->stitchSingle(single_read.mapping, batch, view, single_config, scoring,
                    *workspace, actual));
                workspace.reset(); // Emit the cumulative diagnostic counters.
                compareSelection(single_read.mapping.view(), oracle, actual, config.outFilterMultimapScoreRange);
                const std::array<std::string,4> fields{
                    "windows", "se_bound_evaluated", "se_bound_skipped", "se_bound_capacity_blocked"};
                for (unsigned i = 0; i < fields.size(); ++i)
                    if (capture.count(fields[i]) != expected[i])
                        throw std::runtime_error("unexpected " + fields[i] + ": " + capture.output.str());
                ++cases;
            };
            check({dead, strong, empty, weak, dead, last}, options, scores, {2,2,1,0});
            // Three singleton windows occupy at most three slots before the last window. With a
            // limit of six, equality must preserve the capacity stop at that window.
            check({strong, weak, weak, last}, options, scores, {2,3,2,0});
            auto exact = options;
            exact.alignTranscriptsPerReadNmax = 6;
            check({strong, weak, weak, last}, exact, scores, {3,0,0,2});
            check({weak, strong, weak, last}, options, scores, {3,3,1,0});
            auto equal_score = options;
            equal_score.outFilterMultimapScoreRange = 60 - weak_bound.maximum;
            check({strong, weak, weak, last}, equal_score, scores, {4,3,0,0});
            auto capacity = options;
            capacity.alignTranscriptsPerWindowNmax = 1;
            capacity.alignTranscriptsPerReadNmax = 3;
            check({strong, weak, last}, capacity, scores, {2,0,0,1});
            capacity.alignTranscriptsPerReadNmax = 4;
            check({strong, weak, last}, capacity, scores, {2,2,1,0});
            capacity.alignTranscriptsPerReadNmax = 1;
            check({strong, weak, last}, capacity, scores, {0,0,0,0});
            auto positive = scores; positive.scoreGap = 1;
            check({strong, weak, weak, last}, options, positive, {4,0,0,0});
            positive = scores; positive.scoreGenomicLengthLog2scale = .25;
            check({strong, weak, weak, last}, options, positive, {4,0,0,0});
            check({dead, empty}, options, scores, {0,0,0,0});

            // Reuse each workspace across changing window counts and thresholds.
            // Include tight capacities, score ties, both orientations and windows
            // rejected by finish(), so actual occupancy differs from the bound.
            std::mt19937 pruning_random(71203);
            auto rejected = make_window(0, {seed(0, 100, 1)});
            auto reverse = weak; reverse.orientation = Orientation::Reverse;
            const std::array<AlignmentWindow,7> choices{strong, weak, last, dead, empty, rejected, reverse};
            for (unsigned w : {1u, 3u, 100u}) for (unsigned p : {3u, 10u, 401u}) {
                auto config = options;
                config.alignTranscriptsPerWindowNmax = w;
                config.alignTranscriptsPerReadNmax = p;
                SingleStitchConfig single_config{config, {false, false}};
                auto workspace = checked(krinon_single->createWorkspace(single_config, scores, view, limits, {}));
                for (unsigned repeat = 0; repeat < 60; ++repeat) {
                    WindowBatch batch{view.generation, {}, {}};
                    const unsigned count = repeat % 15;
                    for (unsigned i = 0; i < count; ++i) {
                        batch.windows.push_back(choices[pruning_random() % choices.size()]);
                        batch.windows.back().id = WindowId{i};
                    }
                    CandidateSet actual, oracle;
                    checked(krinon_single->stitchSingle(single_read.mapping, batch, view, single_config, scores,
                        *workspace, actual));
                    checked(krinon_stitch::exhaustiveReference(single_read.mapping.view(), batch, view,
                        *reference, {config, scores}, oracle));
                    compareSelection(single_read.mapping.view(), oracle, actual, config.outFilterMultimapScoreRange);
                    ++cases;
                }
            }
        }
        // At zero score range the second window must recover the same
        // annotation implicitly. Omitting the +2 would prune its tie.
        {
            auto input = prepareSingleFastq("@annotation", text.substr(100, 20) + text.substr(180, 80),
                                          std::string(100, 'I'), 0);
            auto explicit_sj = make_window(0, {seed(0, 100, 20), seed(20, 180, 80)});
            for (auto& part : explicit_sj.seeds) part.sjdb = JunctionId{0};
            auto implicit_sj = make_window(1, {seed(0, 100, 20), seed(20, 180, 80)});
            WindowBatch batch{view.generation, {explicit_sj, implicit_sj}, {}};
            auto options = common;
            options.outFilterMultimapScoreRange = 0;
            SingleStitchConfig config{options, {false, false}};
            auto workspace = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
            CandidateSet actual, oracle;
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view,
                *reference, {options, score}, oracle));
            if (oracle.candidates.size() != 2 || oracle.candidates[0].metrics.score != 100 ||
                oracle.candidates[1].metrics.score != 100)
                throw std::runtime_error("expected two annotated 100-point alignments");
            checked(krinon_single->stitchSingle(input.mapping, batch, view, config, score, *workspace, actual));
            compareSelection(input.mapping.view(), oracle, actual, 0);
            ++cases;
        }
        // Repeated short prefixes beyond the true splice lie past its acceptor. Keep both matching
        // pieces even when reaching the cutoff requires the annotation bonus.
        for (const unsigned count : {8u, 23u, 50u, 64u}) {
            using namespace krinon_stitch;
            const auto sequence = text.substr(100, 20) + text.substr(180, 80);
            auto good = make_window(0, {seed(0, 100, 20), seed(20, 180, 80)});
            auto mixed = make_window(1, {});
            for (std::size_t pos = 500; pos + 2 < text.size() && mixed.seeds.size() < count - 2; ++pos)
                if (text.compare(pos, 2, sequence, 0, 2) == 0) mixed.seeds.push_back(seed(0, pos, 2));
            mixed.seeds.insert(mixed.seeds.end(), good.seeds.begin(), good.seeds.end());
            if (mixed.seeds.size() != count) throw std::runtime_error("missing repeated prefixes");
            for (const auto direction : {Orientation::Forward, Orientation::Reverse}) {
                good.orientation = mixed.orientation = direction;
                auto query = prepareSingleFastq("@seed-bound",
                    direction == Orientation::Forward ? sequence : reverseComplement(sequence),
                    std::string(100, 'I'), 0);
                SeedLinks links;
                const auto keep = viableSeeds(*reference, query.mapping.view(), mixed, 2, 102, links);
                if (keep != (std::uint64_t{3} << (count - 2)))
                    throw std::runtime_error("seed bound missed a splice or kept an isolated prefix");
                auto options = common;
                options.outFilterMultimapScoreRange = 0;
                const SingleStitchConfig config{options, {false, false}, false};
                auto workspace = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
                WindowBatch batch{view.generation, {good, mixed}, {}};
                CandidateSet actual, oracle;
                Settings settings{options, score};
                settings.join_collinear_seeds = false;
                checked(exhaustiveReference(query.mapping.view(), batch, view, *reference, settings, oracle));
                checked(krinon_single->stitchSingle(query.mapping, batch, view, config, score, *workspace, actual));
                compareSelection(query.mapping.view(), oracle, actual, 0);
                ++cases;
            }
        }
        // Include equal and one-point-below scores on either side of the
        // 64-base span penalty, as well as an implicit annotated junction.
        for (const unsigned length : {63u, 64u, 66u, 67u, 100u, 150u}) {
            const auto query = text.substr(100, 20) + text.substr(180, length - 20);
            auto input = prepareSingleFastq("@span", query, std::string(length, 'I'), 0);
            auto joined = make_window(1, {seed(0, 100, 20), seed(20, 180, length - 20)});
            auto singleton = make_window(0, {seed(0, 400, length)});
            auto distant = make_window(2, {seed(0, 2100, 15), seed(length - 16, 2230, 16)});
            for (const auto range : {0, 1, 2}) {
                auto options = common;
                options.outFilterMultimapScoreRange = range;
                SingleStitchConfig config{options, {false, false}};
                auto workspace = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
                WindowBatch batch{view.generation, {singleton, joined, distant}, {}};
                for (unsigned order = 0; order < 2; ++order) {
                    CandidateSet actual, oracle;
                    checked(krinon_single->stitchSingle(input.mapping, batch, view, config, score,
                        *workspace, actual));
                    checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view,
                        *reference, {options, score}, oracle));
                    compareSelection(input.mapping.view(), oracle, actual, range);
                    std::swap(batch.windows[0], batch.windows[1]);
                    ++cases;
                }
            }
        }
        // A 20-base mate loses two span points. Adding the second mate
        // earns two bases and costs two more points. The single-mate path
        // is visited after the pair and must survive this tie in STAR mode.
        // Duplicate starts force the graph path as well as the direct walk.
        {
            auto scoring = scores;
            scoring.scoreGenomicLengthLog2scale = -0.5;
            auto input = preparePairedFastq("@tie/1", text.substr(100, 20), std::string(20, 'I'),
                "@tie/2", reverseComplement(text.substr(260, 2)), std::string(2, 'I'), 0);
            PairedStitchConfig original{common, {}, 0, 0, false};
            auto compatible = original;
            compatible.join_collinear_seeds = false;
            auto sw = checked(star_pair->createWorkspace(compatible, scoring, view, limits, {}));
            auto kw = checked(krinon_pair->createWorkspace(compatible, scoring, view, limits, {}));
            auto old = checked(krinon_pair->createWorkspace(original, scoring, view, limits, {}));
            krinon_stitch::Settings settings{common, scoring};
            settings.join_collinear_seeds = false;
            for (const unsigned copies : {1u, 5u, 63u, 64u}) {
                auto window = make_window(0, std::vector<WindowSeed>(copies, seed(0, 100, 20)));
                window.seeds.push_back(seed(21, 260, 2, 1));
                const WindowBatch batch{view.generation, {window}, {}};
                CandidateSet star, actual, oracle, legacy;
                checked(star_pair->stitchPair(input.mapping, batch, view, compatible, scoring, *sw, star));
                checked(krinon_pair->stitchPair(input.mapping, batch, view, compatible, scoring, *kw, actual));
                checked(krinon_pair->stitchPair(input.mapping, batch, view, original, scoring, *old, legacy));
                checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference, settings, oracle));
                if (star.candidates.size() != 2 || star.candidates[0].single_mate != MateId::First ||
                    star.candidates[1].single_mate || star.candidates[0].metrics.score != 18 ||
                    star.candidates[1].metrics.score != 18 || snapshot(star) != snapshot(actual) ||
                    snapshot(star) != snapshot(oracle))
                    throw std::runtime_error("paired tie differs from STAR\n" + snapshot(star) + "\n" + snapshot(actual));
                if (legacy.candidates.size() != 1 || legacy.candidates[0].single_mate)
                    throw std::runtime_error("default paired config lost the longest-coverage tie rule");
                if (copies == 1) {
                    auto selected = compatible;
                    selected.selected_alignments_only = true;
                    auto work = checked(krinon_pair->createWorkspace(selected, scoring, view, limits, {}));
                    checked(krinon_pair->stitchPair(input.mapping, batch, view, selected, scoring, *work, actual));
                    compareSelection(input.mapping.view(), oracle, actual, common.outFilterMultimapScoreRange);
                    ++cases;
                }
                ++cases;
            }
        }
        // The second seed ends before the first mate's final seed, but
        // its extension produces a valid overlapping pair. Fourteen seeds
        // also give 16,383 valid chains when collinear merges are enabled,
        // enough to exceed the original direct walk's attempt limit.
        {
            auto input = preparePairedFastq("@overlap/1", text.substr(100, 60), std::string(60, 'I'),
                "@overlap/2", reverseComplement(text.substr(110, 60)), std::string(60, 'I'), 0);
            for (const bool collinear : {false, true}) {
                PairedStitchConfig config{common, {}, 0, 0, false, collinear};
                auto workspace = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
                krinon_stitch::Settings settings{common, scores};
                settings.join_collinear_seeds = collinear;
                auto window = make_window(0, {});
                if (collinear) {
                    for (unsigned i = 0; i < 13; ++i)
                        window.seeds.push_back(seed(4 * i, 100 + 4 * i, 4));
                } else {
                    window.seeds.assign(63, seed(0, 100, 60));
                }
                window.seeds.push_back(seed(61, 110, 10, 1));
                const WindowBatch batch{view.generation, {window}, {}};
                CandidateSet actual, oracle;
                checked(krinon_pair->stitchPair(input.mapping, batch, view, config, scores, *workspace, actual));
                checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference, settings, oracle));
                if (snapshot(actual) != snapshot(oracle) || !actual.best ||
                    actual.candidates[actual.best->value].metrics.score != 120)
                    throw std::runtime_error("overlapping mate lost in a large paired window");
                ++cases;
            }
        }
        // The second mate starts five bases before the first. At the
        // exact protrusion limit the root must still allow a mate change.
        for (const unsigned protrusion : {4u, 5u, 6u}) {
            auto input = preparePairedFastq("@protrude/1", text.substr(100, 60), std::string(60, 'I'),
                "@protrude/2", reverseComplement(text.substr(95, 60)), std::string(60, 'I'), 0);
            auto window = make_window(0, std::vector<WindowSeed>(5, seed(0, 100, 60)));
            window.seeds.push_back(seed(61, 95, 60, 1));
            const WindowBatch batch{view.generation, {window}, {}};
            PairedStitchConfig config{common, {}, 0, protrusion, false};
            auto workspace = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
            CandidateSet actual, oracle;
            checked(krinon_pair->stitchPair(input.mapping, batch, view, config, scores, *workspace, actual));
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference,
                {common, scores, {}, 0, protrusion}, oracle));
            if (snapshot(actual) != snapshot(oracle) || !actual.best ||
                actual.candidates[actual.best->value].metrics.score != (protrusion < 5 ? 60 : 120))
                throw std::runtime_error("cross-mate join changed the protrusion boundary");
            ++cases;
        }
        // Both mates span the same annotated intron, with different
        // lengths on either side. An upper bound must credit both inner
        // extensions and both junction bonuses even on the reverse strand.
        for (unsigned mode = 0; mode < 32; ++mode) {
            auto options = common;
            options.outFilterMultimapScoreRange = mode & 1;
            const bool reverse = mode & 2;
            const bool force = mode & 4;
            const bool collinear = mode & 8;
            PairedStitchConfig config{options, {{{force, force}, {force, force}}}, 0, 0, false, collinear};
            auto workspace = checked(krinon_pair->createWorkspace(config, score, view, limits, {}));
            krinon_stitch::Settings settings{options, score, config.force_end_extension};
            settings.join_collinear_seeds = collinear;
            auto first = text.substr(100, 20) + text.substr(180, 30);
            auto second = reverseComplement(text.substr(106, 14) + text.substr(180, 46));
            if (reverse) std::swap(first, second);
            auto input = preparePairedFastq("@spliced/1", first, std::string(first.size(), 'I'),
                "@spliced/2", second, std::string(second.size(), 'I'), 0);
            auto window = make_window(0, {seed(3, 103, 12), seed(9, 109, 11), seed(20, 180, 9), seed(28, 188, 13),
                seed(53, 108, 10, 1), seed(56, 111, 9, 1), seed(65, 180, 11, 1), seed(84, 199, 15, 1)});
            if (reverse) {
                window.orientation = Orientation::Reverse;
                for (auto& s : window.seeds) s.mate = s.mate == MateId::First ? MateId::Second : MateId::First;
            }
            if (mode & 16)
                for (const auto i : {1, 2, 5, 6}) window.seeds[i].sjdb = JunctionId{0};
            const WindowBatch batch{view.generation, {window}, {}};
            CandidateSet actual, oracle;
            checked(krinon_pair->stitchPair(input.mapping, batch, view, config, score, *workspace, actual));
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference, settings, oracle));
            if (snapshot(actual) != snapshot(oracle) || !actual.best ||
                actual.candidates[actual.best->value].metrics.score != 112)
                throw std::runtime_error("spliced paired score bound failed for mode " + std::to_string(mode) +
                    "\n" + snapshot(actual) + "\n" + snapshot(oracle));
            ++cases;
            // The first copy raises the global threshold. The second
            // must retain all equally scoring paired paths, in order.
            auto duplicate = window;
            duplicate.id = WindowId{1};
            const WindowBatch both{view.generation, {window, duplicate}, {}};
            config.selected_alignments_only = true;
            auto selected = checked(krinon_pair->createWorkspace(config, score, view, limits, {}));
            checked(krinon_pair->stitchPair(input.mapping, both, view, config, score, *selected, actual));
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), both, view, *reference, settings, oracle));
            compareSelection(input.mapping.view(), oracle, actual, options.outFilterMultimapScoreRange);
            ++cases;
        }
        // Both mates must cross the annotated intron. The first mate
        // starts on diagonal 100 and ends on 160. The second starts at
        // genomic position 105, so testing the last diagonal would wrongly
        // drop the only transition that permits two splice rewards.
        {
            auto first = text.substr(100, 20) + text.substr(180, 30);
            auto second = reverseComplement(text.substr(105, 15) + text.substr(180, 35));
            auto input = preparePairedFastq("@roots/1", first, std::string(50, 'I'),
                "@roots/2", second, std::string(50, 'I'), 0);
            auto window = make_window(0, {seed(0, 100, 20), seed(20, 180, 30),
                seed(51, 105, 15, 1), seed(66, 180, 35, 1)});
            for (auto& piece : window.seeds) piece.sjdb = JunctionId{0};
            for (unsigned i = 0; i < 4; ++i) {
                const auto copy = window.seeds[2 * i];
                window.seeds.insert(window.seeds.begin() + 2 * i, copy);
            }
            const WindowBatch batch{view.generation, {window}, {}};
            PairedStitchConfig config{common, {}, 0, 0, false, false, true};
            auto workspace = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
            krinon_stitch::Settings settings{common, scores};
            settings.join_collinear_seeds = false;
            CandidateSet actual, oracle;
            checked(krinon_pair->stitchPair(input.mapping, batch, view, config, scores, *workspace, actual));
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference, settings, oracle));
            if (!actual.best || actual.candidates[actual.best->value].metrics.score != 104)
                throw std::runtime_error("cross-mate join lost the doubly spliced alignment");
            compareSelection(input.mapping.view(), oracle, actual, common.outFilterMultimapScoreRange);
            ++cases;
        }
        // Four seeds exercise the small direct walk. In the five-seed
        // case the same downstream exon also occurs at 270. The first
        // branch disagrees with the other mate and its sibling must still
        // reach the shared junction at 180. Doubling each seed enables the
        // bounded walk, with exactly the same candidate paths.
        {
            auto sequence = text;
            sequence[119] = sequence[180] = 'C';
            sequence.replace(268, 37, sequence.substr(178, 37));
            auto local_bases = std::make_shared<std::vector<BaseCode>>(*bases);
            for (unsigned i = 0; i < sequence.size(); ++i)
                (*local_bases)[i] = static_cast<BaseCode>(std::string_view("ACGT").find(sequence[i]));
            auto local_storage = std::make_shared<GenomeStorage>(*storage);
            local_storage->sequence_storage = local_bases;
            local_storage->forward = *local_bases;
            std::vector<SjdbEntry> junctions{
                {{0}, {{120}, {180}}, {{120}, {180}}, Strand::Plus, Motif::GT_AG, 0, 0, {104}, {180}},
                {{1}, {{120}, {270}}, {{120}, {270}}, Strand::Plus, Motif::GT_AG, 0, 0, {104}, {270}},
                {{2}, {{121}, {181}}, {{121}, {181}}, Strand::Plus, Motif::Noncanonical, 0, 0, {105}, {181}}};
            auto local = std::make_shared<GenomeReferenceData>(local_storage, junctions, std::vector<BaseCode>{}, 16);
            const auto local_view = local->view();
            const auto stitcher = checked(makeKrinonPairedStitcher(local));
            auto options = common;
            options.outFilterIntronMotifs = "None";
            options.outSAMstrandField = "None";
            PairedStitchConfig config{options, {}, 0, 0, false, false};
            auto workspace = checked(stitcher->createWorkspace(config, scores, local_view, limits, {}));
            krinon_stitch::Settings settings{options, scores};
            settings.join_collinear_seeds = false;
            for (const unsigned variant : {0u, 1u, 2u})
            for (const bool reverse : {false, true})
            for (const unsigned copies : {1u, 2u}) {
                // Shifting both endpoints preserves intron length and creates a distinct splice
                // node.
                const auto shift = unsigned(variant == 1);
                auto first = sequence.substr(100, 20) + sequence.substr(180, 30);
                auto second = reverseComplement(sequence.substr(105 + shift, 15) +
                                                sequence.substr(180 + shift, 35));
                if (reverse) std::swap(first, second);
                auto input = preparePairedFastq("@shared/1", first, std::string(50, 'I'),
                    "@shared/2", second, std::string(50, 'I'), 0);
                auto window = make_window(0, {});
                window.orientation = reverse ? Orientation::Reverse : Orientation::Forward;
                const auto append = [&](WindowSeed s, unsigned junction) {
                    s.sjdb = JunctionId{junction};
                    if (reverse) s.mate = s.mate == MateId::First ? MateId::Second : MateId::First;
                    window.seeds.insert(window.seeds.end(), copies, s);
                };
                append(seed(0,100,20), 0);
                append(seed(20,180,30), 0);
                append(seed(51,105 + shift,15,1), variant == 2 ? 1 : 2 * shift);
                if (variant == 2) append(seed(66,270,35,1), 1);
                append(seed(66,180 + shift,35,1), 2 * shift);
                const WindowBatch batch{local_view.generation, {window}, {}};
                CandidateSet actual, oracle;
                checked(stitcher->stitchPair(input.mapping, batch, local_view, config, scores, *workspace, actual));
                checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, local_view, *local, settings, oracle));
                if (snapshot(actual) != snapshot(oracle) || !actual.best ||
                    (actual.candidates[actual.best->value].metrics.score == 104) != (shift == 0))
                    throw std::runtime_error("shared junction differs from exhaustive walk, variant " +
                        std::to_string(variant) + "\n" + snapshot(actual) + "\n" + snapshot(oracle));
                ++cases;
            }
        }
        // A three-base insertion is needed for both copies to tie.
        // The mates overlap by 15 reference bases, so each copy must
        // receive all 110 matches before the insertion penalty.
        for (const bool reverse : {false, true}) {
            auto first = text.substr(400, 20) + "TAG" + text.substr(420, 30);
            auto second = reverseComplement(text.substr(435, 60));
            if (reverse) std::swap(first, second);
            auto input = preparePairedFastq("@insert/1", first, std::string(first.size(), 'I'),
                "@insert/2", second, std::string(second.size(), 'I'), 0);
            auto window = make_window(0, {seed(0, 400, 15), seed(9, 409, 11), seed(23, 420, 16), seed(37, 434, 16),
                seed(54, 435, 15, 1), seed(67, 448, 18, 1), seed(82, 463, 18, 1), seed(104, 485, 10, 1)});
            if (reverse) {
                window.orientation = Orientation::Reverse;
                for (auto& s : window.seeds) s.mate = s.mate == MateId::First ? MateId::Second : MateId::First;
            }
            auto copy = window;
            copy.id = WindowId{1};
            const WindowBatch batch{view.generation, {window, copy}, {}};
            auto options = common;
            options.outFilterMultimapScoreRange = 0;
            options.insertion_flush_right = false;
            PairedStitchConfig config{options, {}, 0, 0, false, false, true};
            for (const auto [open, base] : {std::pair{0, 0}, std::pair{-2, -2}, std::pair{-3, -1}}) {
                auto scoring = scores;
                scoring.scoreInsOpen = open;
                scoring.scoreInsBase = base;
                auto workspace = checked(krinon_pair->createWorkspace(config, scoring, view, limits, {}));
                krinon_stitch::Settings settings{options, scoring};
                settings.join_collinear_seeds = false;
                CandidateSet actual, oracle;
                checked(krinon_pair->stitchPair(input.mapping, batch, view, config, scoring, *workspace, actual));
                checked(krinon_stitch::exhaustiveReference(input.mapping.view(), batch, view, *reference, settings, oracle));
                if (!oracle.best || oracle.candidates[oracle.best->value].metrics.score != 110 + open + 3 * base)
                    throw std::runtime_error("missing paired insertion in score-bound fixture");
                compareSelection(input.mapping.view(), oracle, actual, 0);
                ++cases;
            }
        }
        auto paired_read = preparePairedFastq("@windows/1", text.substr(100,60), std::string(60,'I'),
            "@windows/2", reverseComplement(text.substr(260,60)), std::string(60,'I'), 0);
        // Compare the early decision to both exact thresholds, including
        // ties on either mate and reflected read coordinates.
        for (unsigned mode = 0; mode < 16; ++mode) {
            const auto mate = mode & 1;
            const bool reverse = mode & 2;
            const unsigned offset = (mate ^ unsigned(reverse)) * 61;
            const unsigned locus = mode & 4 ? 2990 : mate ? 260 : 100;
            auto window = make_window(0, {seed(offset + 13, locus, 5, mate)});
            if (mode & 8) window.seeds.push_back(seed(offset + 30, locus + 5, 5, mate));
            if (reverse) window.orientation = Orientation::Reverse;
            const auto& read = paired_read.mapping.view();
            const auto exact = krinon_stitch::windowScoreBound(*reference, read, window, 2);
            for (const auto required : {exact.maximum, exact.maximum + 1, std::int64_t(125)}) {
                for (const int shift : {-1, 0, 1}) {
                    std::array<Score, 2> best{};
                    best[mate] = static_cast<Score>(exact.maximum + shift);
                    const auto stopped = krinon_stitch::windowScoreBound(*reference, read, window, 2, required, &best);
                    const auto skip = [&](const auto& bound) {
                        return bound.maximum < required && bound.mates[0] <= best[0] && bound.mates[1] <= best[1];
                    };
                    if (skip(exact) != skip(stopped))
                        throw std::runtime_error("paired window early exit changed a threshold decision");
                    ++cases;
                }
            }
        }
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
        // The final-selection contract allows pruning a path that improves the other mate's score.
        // Check capacity stops, diagnostics and RNG choices against exhaustive enumeration.
        {
            auto dead = strong;
            dead.alive = false;
            const auto empty = make_window(0, {});
            const auto check = [&](std::vector<AlignmentWindow> windows, unsigned width,
                                   unsigned limit, int range, unsigned kept) {
                auto options = common;
                options.alignTranscriptsPerWindowNmax = width;
                options.alignTranscriptsPerReadNmax = limit;
                options.outFilterMultimapScoreRange = range;
                PairedStitchConfig config{options, {}, 0, 0, false};
                config.selected_alignments_only = true;
                auto workspace = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
                for (unsigned i = 0; i < windows.size(); ++i) windows[i].id = WindowId{i};
                WindowBatch batch{view.generation, std::move(windows), {}};
                CandidateSet actual, oracle;
                checked(krinon_pair->stitchPair(paired_read.mapping, batch, view, config, scores, *workspace, actual));
                checked(krinon_stitch::exhaustiveReference(paired_read.mapping.view(), batch, view,
                    *reference, {options, scores}, oracle));
                compareSelection(paired_read.mapping.view(), oracle, actual, range);
#ifndef KRINON_KEEP_PAIRED_WINDOW_BOUND
                if (!std::getenv("KRINON_STITCH_GRAPH_STATS") && actual.windows.size() != kept)
                    throw std::runtime_error("unexpected paired window pruning at limit " + std::to_string(limit));
#endif
                ++cases;
            };
            check({}, 3, 10, 1, 0);
            check({dead, empty}, 3, 10, 1, 0);
            check({strong, second_weak, last}, 1, 1, 1, 0);
            check({strong, second_weak, last}, 1, 3, 1, 2);
            check({strong, second_weak, last}, 1, 4, 1, 2);
            check({strong, dead, second_weak, empty, last}, 3, 5, 1, 2);
            check({strong, dead, second_weak, empty, last}, 3, 6, 1, 2);
            check({pair, strong, last}, 3, 10, 59, 1);
            check({pair, strong, last}, 3, 10, 60, 3);
            check({pair, strong, last}, 0, 10, 1, 0);
        }
        {
            using namespace krinon_stitch;
            StitchGraph graph;
            auto w = make_window(0, {seed(0,100,10),seed(0,100,20),seed(10,110,10)});
            const auto a = graph.seed(initialPath(w,0));
            const auto b = graph.seed(initialPath(w,1));
            const auto c = graph.seed(initialPath(w,2));
            if (graph.exons[a].from != graph.exons[b].from || graph.exons[b].to != graph.exons[c].to ||
                graph.exons[a].to == graph.exons[c].from)
                throw std::runtime_error("coordinate nodes did not merge within their bipartite class");
            w = make_window(0, {seed(2048,1ULL<<60,10),seed(2048,1ULL<<60,10),seed(2049,1ULL<<60,10)});
            const auto x = graph.seed(initialPath(w,0));
            const auto y = graph.seed(initialPath(w,1));
            const auto z = graph.seed(initialPath(w,2));
            if (graph.exons[x].from != graph.exons[y].from || graph.exons[x].from == graph.exons[z].from ||
                graph.exons[x].from == graph.exons[a].from)
                throw std::runtime_error("large-coordinate node fallback aliases different coordinates");
            ++cases;
        }
        {
            auto options = common;
            options.alignTranscriptsPerWindowNmax = 10;
            PairedStitchConfig config{options, {}, 50, 0, false};
            auto workspace = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
            auto input = preparePairedFastq("@mate-retention/1", std::string(20,'A'), std::string(20,'I'),
                "@mate-retention/2", std::string(20,'G'), std::string(20,'I'), 0);
            auto window = make_window(0, {seed(0,2000,20),seed(0,2100,20),
                seed(21,2040,10,1),seed(21,2140,20,1)});
            WindowBatch windows{view.generation,{window},{}};
            CandidateSet actual, expected;
            checked(krinon_pair->stitchPair(input.mapping, windows, view, config, scores, *workspace, actual));
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), windows, view, *reference,
                {config.common,scores,config.force_end_extension,config.alignMatesGapMax,0}, expected));
            if (snapshot(actual) != snapshot(expected))
                throw std::runtime_error("single mate lost when its paired dominator leaves the score range\n" +
                    snapshot(actual) + "\n" + snapshot(expected));
            if (expected.candidates.size() != 2 || !expected.candidates[1].single_mate ||
                expected.candidates[1].genome_start.value != 2000)
                throw std::runtime_error("single-mate retention fixture did not exercise recovery");
            ++cases;
        }
        {
            using namespace krinon_stitch;
            const auto input = prepareSingleFastq("@revived-edge", text.substr(1610,20)+text.substr(1700,20), std::string(40,'I'), 0);
            const auto window = make_window(0, {seed(0,1610,15), seed(15,1625,5), seed(20,1700,20)});
            Settings settings{common, score};
            HistoryPool histories;
            ExtensionCache extensions;
            TransitionCache transitions;
            histories.reset(); extensions.reset(); transitions.reset(true);
            TransitionEngine engine(*reference, input.mapping.view(), window, settings, histories, extensions, transitions);
            PathState result, merged;
            const auto pair = geometry(window.seeds[1], window.seeds[2]);
            if (engine.join(initialPath(window,1), 2, pair, result))
                throw std::runtime_error("short-tail fixture unexpectedly stitched");
            if (engine.join(initialPath(window,1), 2, pair, result))
                throw std::runtime_error("repeated short-tail failure was lost");
#ifndef KRINON_RETRY_FAILED_JOINS
            if (transitions.hits != 1) throw std::runtime_error("short-tail failure was recomputed");
#endif
            // A mismatch budget failure belongs to one prefix. The same seed pair succeeds
            // immediately on a fresh prefix.
            auto exhausted = initialPath(window,0);
            exhausted.counts.mismatches = input.mapping.view().budget.mismatch_limit + 1;
            if (engine.join(exhausted, 1, geometry(window.seeds[0],window.seeds[1]), merged))
                throw std::runtime_error("over-budget prefix accepted");
            if (!engine.join(initialPath(window,0), 1, geometry(window.seeds[0],window.seeds[1]), merged) ||
                !engine.join(merged, 2, pair, result) || result.blocks != 2 || result.counts.mismatches != 0)
                throw std::runtime_error("context-dependent edge was permanently discarded");
            verifyTransitions(*reference, input.mapping.view(), window, settings);
            SingleStitchConfig config{common, {false,false}};
            auto workspace = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
            CandidateSet graph, oracle;
            const WindowBatch windows{view.generation,{window},{}};
            checked(krinon_single->stitchSingle(input.mapping, windows, view, config, score, *workspace, graph));
            checked(exhaustiveReference(input.mapping.view(), windows, view, *reference, settings, oracle));
            if (snapshot(graph) != snapshot(oracle)) throw std::runtime_error("revived edge changed the exact result");

            // STAR short-read scoring extends the first two seeds independently and keeps their
            // tails separate.
            settings.join_collinear_seeds = false;
            if (engine.join(initialPath(window,0), 1, geometry(window.seeds[0],window.seeds[1]), merged))
                throw std::runtime_error("STAR mode directly connected collinear seeds");
            config.join_collinear_seeds = false;
            auto compatible = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
            auto original = checked(star_single->createWorkspace(config, score, view, limits, {}));
            for (unsigned start : {12u, 15u, 17u}) {
                auto example = make_window(0, {seed(0,1610,15), seed(start,1610+start,20-start), seed(20,1700,20)});
                const WindowBatch batch{view.generation,{example},{}};
                CandidateSet expected, actual;
                checked(star_single->stitchSingle(input.mapping, batch, view, config, score, *original, expected));
                checked(krinon_single->stitchSingle(input.mapping, batch, view, config, score, *compatible, actual));
                if (snapshot(actual) != snapshot(expected))
                    throw std::runtime_error("collinear seed handling differs from STAR");
            }
            ++cases;
        }
        // Put both seeds on either side of the spacer and check local
        // acceptance, scores and coordinates against the STAR kernel.
        krinon_stitch::Settings pair_transfers{common, score};
        pair_transfers.junction_filter = std::make_shared<krinon_stitch::JunctionFilter>(reference->junctions());
        const auto check_same_mate = [&](const std::string& query, const AlignmentWindow& example) {
            const bool reverse = example.orientation == Orientation::Reverse;
            const auto other = text.substr(400, 30);
            for (const bool after : {false, true}) {
                auto first = after ? other : query;
                auto second = reverseComplement(after ? query : other);
                if (reverse) std::swap(first, second);
                auto input = preparePairedFastq("@gap/1", first, std::string(first.size(), 'I'),
                    "@gap/2", second, std::string(second.size(), 'I'), 0);
                auto read = input.mapping.view();
                auto window = example;
                for (auto& piece : window.seeds) {
                    piece.mate = reverse != after ? MateId::Second : MateId::First;
                    if (after) piece.read_start.value += other.size() + 1;
                }
                for (const auto budget : {0u, 32u}) {
                    read.budget.mismatch_limit = budget;
                    verifyTransitions(*reference, read, window, pair_transfers);
                    ++cases;
                }
            }
        };
        // Check the splice recount at vector boundaries against the
        // independent STAR transition implementation, including ambiguous
        // query bases and the same junction in both orientations.
        for (const auto gap : {0u, 1u, 7u, 8u, 9u, 15u, 16u, 31u, 32u, 63u, 64u, 65u, 127u, 128u, 129u}) {
            for (const auto left : {gap / 3, gap / 2, (2 * gap) / 3}) {
                const auto right = gap - left;
                const auto bases = text.substr(20, 100) + text.substr(180, 121);
                for (unsigned mode = 0; mode < 6; ++mode) {
                    const bool reverse = mode & 1;
                    auto q = bases;
                    for (auto i = 100 - left; mode >= 2 && i < 100 + right; i += 11)
                        q[i] = mode >= 4 ? 'N' : q[i] == 'A' ? 'C' : 'A';
                    auto input = prepareSingleFastq("@recount", reverse ? reverseComplement(q) : q,
                        std::string(q.size(), 'I'), 0);
                    auto example = make_window(0, {seed(0, 20, 100 - left),
                        seed(100 + right, 180 + right, 121 - right)});
                    example.orientation = reverse ? Orientation::Reverse : Orientation::Forward;
                    verifyTransitions(*reference, input.mapping.view(), example, {common, score});
                    check_same_mate(q, example);
                    ++cases;
                }
            }
        }
        // An insertion exchanges the two roles in the 32-position test.
        for (const unsigned gap : {31u, 32u, 33u, 64u}) {
            auto example = make_window(0, {seed(0, 400, 10), seed(13 + gap, 410 + gap, 10)});
            auto query = text.substr(400, 10 + gap) + "TAG" + text.substr(410 + gap, 10);
            for (const auto direction : {Orientation::Forward, Orientation::Reverse}) {
                example.orientation = direction;
                check_same_mate(query, example);
                auto changed = query;
                changed[10] = changed[13] = query[10] == 'A' ? 'C' : 'A';
                check_same_mate(changed, example);
                changed[13] = 'N';
                check_same_mate(changed, example);
            }
        }
        // A dense collinear graph has millions of seed subsets but many
        // equivalent states. Its exact output is a single perfect alignment.
        {
            auto options = common;
            options.alignTranscriptsPerWindowNmax = 100;
            options.alignSoftClipAtReferenceEnds = true;
            SingleStitchConfig config{options, {false, false}};
            auto input = prepareSingleFastq("@dense", text.substr(400,48), std::string(48,'I'), 0);
            auto dense = make_window(0, {});
            for (unsigned i = 0; i < 24; ++i) dense.seeds.push_back(seed(2*i, 400+2*i, 2));
            WindowBatch windows{view.generation, {dense}, {}};
            auto workspace = checked(krinon_single->createWorkspace(config, scores, view, limits, {}));
            CandidateSet actual;
            checked(krinon_single->stitchSingle(input.mapping, windows, view, config, scores, *workspace, actual));
            if (actual.candidates.size() != 1 || actual.candidates[0].metrics.score != 48 ||
                actual.candidates[0].metrics.matches != 48 || actual.candidates[0].blocks.size() != 1 ||
                actual.candidates[0].blocks[0].genome_start.value != 400 || actual.candidates[0].blocks[0].length != 48)
                throw std::runtime_error("dense exact graph lost the perfect merged exon");
            ++cases;
            // Reuse immutable kernels/reference across 32 independent workspaces.
            // A smaller graph keeps this concurrency check focused on isolation.
            windows.windows[0].seeds.resize(6);
            checked(krinon_single->stitchSingle(input.mapping, windows, view, config, scores, *workspace, actual));
            const auto expected = snapshot(actual);
            std::array<std::string,32> outputs;
            std::vector<std::thread> threads;
            for (unsigned i = 0; i < outputs.size(); ++i) threads.emplace_back([&, i] {
                try {
                    auto local = checked(krinon_single->createWorkspace(config, scores, view, limits, {}));
                    CandidateSet candidate;
                    for (unsigned reuse = 0; reuse < 4; ++reuse) {
                        checked(krinon_single->stitchSingle(input.mapping, windows, view, config, scores, *local, candidate));
                        if (snapshot(candidate) != expected) throw std::runtime_error("workspace reuse/thread mismatch");
                    }
                    outputs[i] = snapshot(candidate);
                } catch (const std::exception& e) { outputs[i] = e.what(); }
            });
            for (auto& thread : threads) thread.join();
            for (const auto& result : outputs) if (result != expected) throw std::runtime_error(result);
            cases += outputs.size();
        }
        std::cout << cases << " exhaustive and multi-window comparisons agree; score bounds verified; "
                  << legacy_differences << " legacy snapshots changed under the batch/high-score retention policy\n";
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
