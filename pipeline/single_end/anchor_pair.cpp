#include "anchor_pair.hpp"
#include "../../seed_search/native_capability.hpp"
#include "../../stitching/krinon_state.hpp"
#include <algorithm>
#include <bit>
#include <cstdio>
#include <cstdlib>
namespace krinon::star2711b {
namespace {
#ifdef KRINON_COMPLETE_SINGLE_SEEDS
constexpr bool simplify_exact = false;
#else
constexpr bool simplify_exact = true;
#endif
// Keep eligibility checks local to the algorithm. Other scoring and selection policies use the
// complete search.
SeedConfig supportedSeed() { return {50, 0, 1.0, 10000, 1000, 12, 5, 10, 0}; }
ScoreConfig supportedScore() { return {0, -8, -4, -8, -2, -2, -2, -2, 1, 2, -0.25}; }
SelectionConfig supportedSelection() { return {1, 10, {}, "Old_2.4", "OneBestScore"}; }
StitchCommonConfig supportedStitch() {
    return {21,     0,     5,       3,    {0, -1, 0, 0}, 0,      0.66,
            100,    10000, "Local", true, false,         "None", "RemoveInconsistentStrands",
            "None", 0.3,   1};
}
bool equal(const SeedConfig &a, const SeedConfig &b) {
    return a.seedSearchStartLmax == b.seedSearchStartLmax && a.seedSearchLmax == b.seedSearchLmax &&
           a.seedSearchStartLmaxOverLread == b.seedSearchStartLmaxOverLread &&
           a.seedMultimapNmax == b.seedMultimapNmax && a.seedPerReadNmax == b.seedPerReadNmax &&
           a.seedSplitMin == b.seedSplitMin && a.seedMapMin == b.seedMapMin &&
           a.maxNsplit == b.maxNsplit && a.outFilterMatchNmin == b.outFilterMatchNmin;
}
bool equal(const ScoreConfig &a, const ScoreConfig &b) {
    return a.scoreGap == b.scoreGap && a.scoreGapNoncan == b.scoreGapNoncan &&
           a.scoreGapGCAG == b.scoreGapGCAG && a.scoreGapATAC == b.scoreGapATAC &&
           a.scoreDelOpen == b.scoreDelOpen && a.scoreDelBase == b.scoreDelBase &&
           a.scoreInsOpen == b.scoreInsOpen && a.scoreInsBase == b.scoreInsBase &&
           a.scoreStitchSJshift == b.scoreStitchSJshift && a.sjdbScore == b.sjdbScore &&
           a.scoreGenomicLengthLog2scale == b.scoreGenomicLengthLog2scale;
}
bool equal(const StitchCommonConfig &a, const StitchCommonConfig &b) {
    return a.alignIntronMin == b.alignIntronMin && a.alignIntronMax == b.alignIntronMax &&
           a.alignSJoverhangMin == b.alignSJoverhangMin &&
           a.alignSJDBoverhangMin == b.alignSJDBoverhangMin &&
           a.alignSJstitchMismatchNmax == b.alignSJstitchMismatchNmax &&
           a.alignSplicedMateMapLmin == b.alignSplicedMateMapLmin &&
           a.alignSplicedMateMapLminOverLmate == b.alignSplicedMateMapLminOverLmate &&
           a.alignTranscriptsPerWindowNmax == b.alignTranscriptsPerWindowNmax &&
           a.alignTranscriptsPerReadNmax == b.alignTranscriptsPerReadNmax &&
           a.alignEndsType == b.alignEndsType &&
           a.alignSoftClipAtReferenceEnds == b.alignSoftClipAtReferenceEnds &&
           a.insertion_flush_right == b.insertion_flush_right &&
           a.outFilterIntronMotifs == b.outFilterIntronMotifs &&
           a.outFilterIntronStrands == b.outFilterIntronStrands &&
           a.outSAMstrandField == b.outSAMstrandField &&
           a.outFilterMismatchNoverLmax == b.outFilterMismatchNoverLmax &&
           a.outFilterMultimapScoreRange == b.outFilterMultimapScoreRange;
}
bool equal(const WindowConfig &a, const WindowConfig &b) {
    return a.winAnchorMultimapNmax == b.winAnchorMultimapNmax && a.winBinNbits == b.winBinNbits &&
           a.winBinChrNbits == b.winBinChrNbits && a.winBinN == b.winBinN &&
           a.winAnchorDistNbins == b.winAnchorDistNbins && a.winFlankNbins == b.winFlankNbins &&
           a.seedPerWindowNmax == b.seedPerWindowNmax &&
           a.seedNoneLociPerWindow == b.seedNoneLociPerWindow &&
           a.alignWindowsPerReadNmax == b.alignWindowsPerReadNmax &&
           a.winReadCoverageRelativeMin == b.winReadCoverageRelativeMin &&
           a.winReadCoverageBasesMin == b.winReadCoverageBasesMin;
}
bool equal(const CompatibilityLimits &a, const CompatibilityLimits &b) {
    return a.max_combined_read_length == b.max_combined_read_length &&
           a.max_name_length == b.max_name_length && a.max_blocks == b.max_blocks &&
           a.max_multimaps == b.max_multimaps && a.max_sj_repeat_search == b.max_sj_repeat_search;
}
bool equal(const SelectionConfig &a, const SelectionConfig &b) {
    return a.outFilterMultimapScoreRange == b.outFilterMultimapScoreRange &&
           a.outFilterMultimapNmax == b.outFilterMultimapNmax &&
           a.outSAMmultNmax == b.outSAMmultNmax && a.outMultimapperOrder == b.outMultimapperOrder &&
           a.outSAMprimaryFlag == b.outSAMprimaryFlag;
}
// This hint is only used after ordinary window construction.
bool dualEndHint(const AlignmentWindow &window, std::uint64_t length) {
    const WindowSeed *prefix = nullptr;
    const WindowSeed *suffix = nullptr;
    for (const auto &seed : window.seeds) {
        if (seed.mate != MateId::First || seed.sjdb || !seed.length || seed.length >= length)
            continue;
        if (seed.read_start.value == 0 && (!prefix || seed.length > prefix->length))
            prefix = &seed;
        if (seed.read_start.value <= length && seed.length == length - seed.read_start.value &&
            (!suffix || seed.length > suffix->length))
            suffix = &seed;
    }
    return prefix && suffix && prefix != suffix &&
           suffix->genome_start.value >= suffix->read_start.value &&
           prefix->genome_start.value == suffix->genome_start.value - suffix->read_start.value;
}

bool validWindow(const AlignmentWindow &window, const MappingRead &read,
                 const GenomeReferenceData &genome, std::size_t maximum_seeds) {
    const auto &chromosomes = genome.storage().metadata.chromosomes;
    if (window.chromosome.value >= chromosomes.size() ||
        static_cast<unsigned>(window.orientation) > 1 || window.seeds.size() > maximum_seeds ||
        (window.last_anchor && *window.last_anchor >= window.seeds.size()))
        return false;
    const auto &chromosome = chromosomes[window.chromosome.value];
    const auto length = read.budget.legacy_Lread;
    std::uint64_t first_genome = UINT64_MAX, last_genome = 0;
    for (const auto &seed : window.seeds) {
        if (seed.mate != MateId::First || !seed.length || seed.read_start.value > length ||
            seed.length > length - seed.read_start.value ||
            seed.genome_start.value < chromosome.start.value)
            return false;
        const auto offset = seed.genome_start.value - chromosome.start.value;
        if (offset > chromosome.length || seed.length > chromosome.length - offset ||
            seed.genome_start.value > genome.starGenome().size() ||
            seed.length > genome.starGenome().size() - seed.genome_start.value)
            return false;
        first_genome = std::min(first_genome, seed.genome_start.value);
        last_genome = std::max(last_genome, seed.genome_start.value + seed.length);
    }
    // Geometry uses int for gaps. Certify a window only when every adjusted difference fits in
    // that type.
    return !window.seeds.empty() &&
           last_genome - first_genome <= std::uint64_t(std::numeric_limits<int>::max()) - length;
}

// The complete hit supplies an occurrence of each subword. If all
// multiplicities are one, distribution would discard every shorter seed
// on the same diagonal. Synthetic junctions can split and must be replayed.
bool singleExact(const MappingRead& read, const SeedBatch& seeds, const ReferenceView& view,
                 CandidateSet& out) {
    const auto length = read.budget.legacy_Lread;
    if (seeds.seeds.empty() || seeds.seeds.front().read.end.value != length ||
        seeds.seeds.front().read.begin.value != 0 || length < 2 || length > 255 ||
        !std::all_of(seeds.seeds.begin(), seeds.seeds.end(),
            [](const Seed& s) { return s.multiplicity.value == 1; })) return false;
    struct Hit { ChromosomeId chromosome; Orientation strand; GenomeOffset start; bool ordinary; };
    Hit hit{};
    const auto status = seeds.occurrences->visit(seeds.seeds.front().occurrences,
        [&](const SeedHitView& item) {
            if (item.blocks.size() == 1 && !item.blocks.front().junction)
                hit = {item.chromosome, item.orientation, item.blocks.front().genome_start, true};
            return false;
        });
    if (!hit.ordinary || std::holds_alternative<Failure>(status)) return false;

    out = {};
    out.generation = view.generation;
    out.markers = seeds.markers;
    auto& c = out.candidates.emplace_back();
    c.id = CandidateId{0};
    c.window = WindowId{0};
    c.chromosome = hit.chromosome;
    c.orientation = hit.strand;
    c.original_read_orientation = Orientation(unsigned(hit.strand) ^ read.revert_strand);
    c.single_mate = MateId::First;
    c.genome_start = hit.start;
    c.chromosome_start = view.metadata->chromosomes[hit.chromosome.value].start.value;
    c.read_length = c.genome_length = length;
    c.blocks.push_back({ReadOffset{0}, hit.start, length, MateId::First, {}});
    // supportedScore() fixes the log-span adjustment to -0.25.
    c.metrics.score = Score(length) - (int(std::bit_width(length)) + 1) / 4;
    c.metrics.mapped_length = c.metrics.matches = length;
    c.metrics.unique_seeds = c.metrics.anchor_seeds = 1;
    out.windows.push_back({c.window, {c.id}});
    out.best = c.id;
    return true;
}

class Workspace final : public StageWorkspace {
  public:
    Workspace(std::string semantic, std::unique_ptr<StageWorkspace> s,
              std::unique_ptr<StageWorkspace> w, std::unique_ptr<StageWorkspace> t, bool enabled)
        : seed(std::move(s)), window(std::move(w)), stitch(std::move(t)), eligible(enabled),
          identity_{"anchor-window-certificate-v1", 1, std::move(semantic)} {}
    const WorkspaceIdentity &identity() const noexcept override { return identity_; }
    void reset() noexcept override {
        seed->reset();
        window->reset();
        stitch->reset();
    }
    std::unique_ptr<StageWorkspace> seed, window, stitch;
    SeedBatch seeds;
    WindowBatch windows;
    bool eligible;

  private:
    WorkspaceIdentity identity_;
};

class Mapper final : public ISingleCandidateMapper {
  public:
    Mapper(ReferenceLease reference, std::shared_ptr<const ISeedFinder> seed,
           std::shared_ptr<const IWindowBuilder> window,
           std::shared_ptr<const ISingleStitcher> stitch, SingleCandidateMappingConfig config)
        : reference_(std::move(reference)),
          genome_(dynamic_cast<const GenomeReferenceData *>(reference_.get())),
          seed_(std::move(seed)), window_(std::move(window)), stitch_(std::move(stitch)),
          config_(std::move(config)) {}
    std::string_view backendId() const noexcept override { return "anchor-window-certificate-v1"; }
    Result<std::unique_ptr<StageWorkspace>>
    createWorkspace(const WorkspaceBudget &budget) const override {
        const auto view = reference_->view();
        auto seed = seed_->createWorkspace(config_.limits, budget);
        if (auto *failure = std::get_if<Failure>(&seed))
            return *failure;
        auto window = window_->createWorkspace(config_.window, view, config_.limits, budget);
        if (auto *failure = std::get_if<Failure>(&window))
            return *failure;
        auto stitch =
            stitch_->createWorkspace(config_.stitch, config_.score, view, config_.limits, budget);
        if (auto *failure = std::get_if<Failure>(&stitch))
            return *failure;
        return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(
            std::string(view.semantic_id),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(seed)),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(window)),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(stitch)),
            budget.scratch_bytes_max == UINT64_MAX && budget.hit_page_size == 128));
    }
    Status mapSingle(const SingleMappingRead &typed, StageWorkspace &base,
                     CandidateSet &out) const override {
        auto &w = static_cast<Workspace &>(base);
        const auto &read = typed.view();
        const auto view = reference_->view();
        w.reset();
        const bool simplify = simplify_exact && w.eligible;
        auto status = simplify ? seed_->findForSingleWindows(read, *w.seed, w.seeds)
                               : seed_->find(read, *w.seed, w.seeds);
        if (std::holds_alternative<Failure>(status))
            return status;
        if (simplify && !w.seeds.markers.normal_early_stop && singleExact(read, w.seeds, view, out))
            return std::monostate{};
        if (w.seeds.markers.normal_early_stop) {
            out = {};
            out.generation = view.generation;
            out.markers = w.seeds.markers;
            return std::monostate{};
        }
        status = window_->build(read, w.seeds, view, config_.window, *w.window, w.windows);
        if (std::holds_alternative<Failure>(status))
            return status;
        if (w.windows.markers.normal_early_stop) {
            out = {};
            out.generation = view.generation;
            out.markers = w.windows.markers;
            return std::monostate{};
        }
        // A window below the ordinary score range can still supply a
        // chimeric partner or change the second-best chimeric score.
        if (w.eligible && !config_.stitch.common.chimeric && certify(typed, w, out))
            return std::monostate{};
        // The original window order decides all failures and results on decline.
        return stitch_->stitchSingle(typed, w.windows, view, config_.stitch, config_.score,
                                     *w.stitch, out);
    }

  private:
    bool certify(const SingleMappingRead &typed, Workspace &w, CandidateSet &out) const {
        const auto &read = typed.view();
        const auto length = read.budget.legacy_Lread;
        if (read.mates.size() != 1 || !length || length > config_.limits.max_combined_read_length ||
            read.mates[0].combined_forward_interval.begin.value != 0 ||
            read.mates[0].combined_forward_interval.end.value != length ||
            read.encoded[0].size() != length || read.encoded[2].size() != length ||
            !w.windows.markers.diagnostics.empty())
            return false;
        const auto &common = config_.stitch.common;
        const auto W = common.alignTranscriptsPerWindowNmax, P = common.alignTranscriptsPerReadNmax;
        if (!W || W >= P)
            return false;
        const AlignmentWindow *first = nullptr;
        const AlignmentWindow *preferred = nullptr;
        std::uint64_t count = 0;
        for (const auto &window : w.windows.windows) {
            if (!window.alive || window.seeds.empty())
                continue;
            ++count;
            if (!validWindow(window, read, *genome_, config_.window.seedPerWindowNmax))
                return false;
            if (!first)
                first = &window;
            if (!preferred && dualEndHint(window, length))
                preferred = &window;
        }
        // N * W < P guarantees that the capacity limit permits a visit to this window.
        if (!preferred || preferred == first || count > (P - 1) / W)
            return false;
        for (const auto &window : w.windows.windows)
            if (window.alive && !window.seeds.empty() && &window != preferred &&
                window.seeds.size() > 2)
                return false;
        // With at most two seeds, the solver has at most three finished paths and a single arrival
        // per state. These fit in its smallest preallocation. The trial requires an unrestricted
        // workspace budget.
        try {
            WindowBatch single;
            single.generation = w.windows.generation;
            single.markers = w.windows.markers;
            single.windows.push_back(
                *preferred); // Preserve every real window field and seed order.
            // Reuse the caller's output buffer. The stitcher resets it before work and the
            // delivered blocks own their storage.
            const auto status = stitch_->stitchSingle(
                typed, single, reference_->view(), config_.stitch, config_.score, *w.stitch, out);
            if (std::holds_alternative<Failure>(status) || !out.best ||
                out.best->value >= out.candidates.size() || out.candidates.size() > W ||
                out.markers.normal_early_stop || !out.markers.diagnostics.empty() ||
                out.markers.legacy_map_marker != w.windows.markers.legacy_map_marker)
                return decline(w, out);
            const auto score = out.candidates[out.best->value].metrics.score;
            const auto threshold =
                std::int64_t(score) - std::max(0, common.outFilterMultimapScoreRange);
            for (const auto &window : w.windows.windows) {
                if (!window.alive || window.seeds.empty() || &window == preferred)
                    continue;
                const auto bound = krinon_stitch::windowScoreBound(
                    *genome_, read, window, std::max(0, config_.score.sjdbScore), threshold);
                // Strictness preserves all highest-score ties and the whole selection
                // range. Equality or the unbounded sentinel always declines.
                if (bound.maximum >= threshold)
                    return decline(w, out);
            }
            // For single-end reads, the global mate best is at least the local best. A higher
            // score can only tighten the local retention threshold. Here every other window falls
            // below the selection range, so the preferred window retains its order and best hit.
            // Its candidate IDs start at zero and preserve WindowId. Selection runs once with the
            // same RNG state.
            return true;
        } catch (...) {
            // Defer errors to the full traversal so earlier windows keep priority. run() resets
            // mate scores and solve() resets the graph, pools, caches and results. The trial ends
            // before selection, RNG consumption and output.
            return decline(w, out);
        }
    }
    static bool decline(Workspace &w, CandidateSet &out) noexcept {
        out = {};
        w.stitch->reset();
        return false;
    }
    ReferenceLease reference_;
    const GenomeReferenceData *genome_;
    std::shared_ptr<const ISeedFinder> seed_;
    std::shared_ptr<const IWindowBuilder> window_;
    std::shared_ptr<const ISingleStitcher> stitch_;
    SingleCandidateMappingConfig config_;
};
// One local copied window, <=50 seeds, and fixed state are the only extra
// storage. Trial candidates use the existing output and are destroyed before
// fallback. These conservative ABI bounds include the transient copy itself.
static_assert(sizeof(WindowSeed) <= 64 && sizeof(AlignmentWindow) <= 128);
static_assert(sizeof(WindowBatch) <= 128 && sizeof(Workspace) <= 512);
} // namespace

Result<std::shared_ptr<const ISingleCandidateMapper>> makeAnchorPairMapper(
    ReferenceLease r, std::shared_ptr<const ISeedFinder> seed,
    std::shared_ptr<const IWindowBuilder> window, std::shared_ptr<const ISingleStitcher> stitch,
    const SingleCandidateMappingConfig &c, const SelectionConfig &select, bool truly_single_end) {
    if (!r || !seed || !window || !stitch)
        return Failure{
            ErrorKind::Config, Stage::Plan, {}, 1, "window certificate needs all kernels"};
    const auto *genome = dynamic_cast<const GenomeReferenceData *>(r.get());
    const auto *sc = nativeByteSeedConfig(*seed);
    bool supported =
        truly_single_end && genome && nativeByteReference(*seed) == genome && sc &&
        equal(*sc, supportedSeed()) && window->backendId() == "krinon-window-v1" &&
        stitch->backendId() == "krinon-single-stitch-v1" &&
        equal(c.stitch.common, supportedStitch()) &&
        c.stitch.force_end_extension == std::array<bool, 2>{false, false} &&
        equal(c.score, supportedScore()) && krinon_stitch::scoreBoundApplicable(c.score) &&
        equal(c.limits, CompatibilityLimits{650, 1024, 20, 10000, 255}) &&
        equal(select, supportedSelection()) &&
        select.outFilterMultimapScoreRange == c.stitch.common.outFilterMultimapScoreRange &&
        !std::getenv("KRINON_STITCH_GRAPH_STATS");
    if (genome) {
        const auto bits = std::min<std::uint32_t>(16, genome->storage().chromosome_bin_bits);
        supported =
            supported &&
            equal(c.window,
                  WindowConfig{50, bits, genome->storage().chromosome_bin_bits - bits,
                               (genome->storage().forward.size() + genome->synthetic().size()) /
                                       (1ULL << bits) +
                                   1,
                               9, 4, 50, 10, 10000, 0, 0});
    }
    if (!supported) {
        std::fprintf(
            stderr, "anchor_pair requested=anchor-pair actual=legacy reason=uncertified_binding\n");
        return composeSingleCandidateMapper(std::move(r), std::move(seed), std::move(window),
                                            std::move(stitch), c);
    }
    if (auto status = window->validateSeedContract(seed->outputContract(), c.window);
        std::holds_alternative<Failure>(status))
        return std::get<Failure>(status);
    std::fprintf(stderr,
                 "anchor_pair requested=anchor-pair actual=%s unique_end_shortcut=%d "
                 "true_SE=1 strict_score_range=%d\n",
                 c.stitch.common.chimeric ? "all-windows" : "window-score-certificate",
                 int(simplify_exact), int(!c.stitch.common.chimeric));
    return std::shared_ptr<const ISingleCandidateMapper>(std::make_shared<Mapper>(
        std::move(r), std::move(seed), std::move(window), std::move(stitch), c));
}
} // namespace krinon::star2711b
