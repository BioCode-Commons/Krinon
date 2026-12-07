#include "anchor_pair.hpp"
#include <cstdio>
namespace krinon::star2711b {
Status makeAnchorPairWindow(const AnchorPairHit &h, const GenomeReferenceData &ref,
                            const WindowConfig &c, WindowBatch &out) {
    auto status = makeFullUniqueWindow(h.prefix, ref, c, out);
    if (std::holds_alternative<Failure>(status))
        return status;
    out.windows[0].seeds[0].read_start = ReadOffset{
        h.full.orientation == Orientation::Reverse ? h.full.length - h.prefix.length : 0};
    return std::monostate{};
}
bool anchorPairPostcondition(const AnchorPairHit &h, const MappingRead &r,
                             const CandidateSet &set) noexcept {
    const auto L = h.full.length, m = h.mismatches;
    if (!m || m > 2 || m > r.budget.mismatch_limit || set.markers.normal_early_stop ||
        set.markers.legacy_map_marker || !set.markers.diagnostics.empty() ||
        set.candidates.size() != 1 || !set.best || set.best->value != 0 ||
        set.windows.size() != 1 || set.windows[0].ordered.size() != 1 ||
        set.windows[0].ordered[0].value != 0)
        return false;
    const auto &c = set.candidates[0];
    const auto &x = c.metrics;
    if (c.id.value || c.chromosome.value != h.full.chromosome.value ||
        c.orientation != h.full.orientation || c.original_read_orientation != h.full.orientation ||
        c.single_mate != MateId::First || c.read_start.value || c.original_read_start.value ||
        c.read_length != L || c.genome_start.value != h.full.genome_start.value ||
        c.genome_length != L || c.blocks.size() != 1 || !c.boundaries.empty() ||
        x.matches != L - m || x.mismatches != m || x.mapped_length != L || x.gap_count ||
        x.gap_bases || x.deletion_count || x.deletion_bases || x.insertion_count ||
        x.insertion_bases || x.has_splice)
        return false;
    const auto &b = c.blocks[0];
    return b.read_start.value == 0 && b.genome_start.value == h.full.genome_start.value &&
           b.length == L && b.mate == MateId::First && !b.sjdb;
}
namespace {
class Workspace final : public StageWorkspace {
    WorkspaceIdentity identity_;

  public:
    Workspace(std::string id, std::unique_ptr<StageWorkspace> s, std::unique_ptr<StageWorkspace> w,
              std::unique_ptr<StageWorkspace> t, bool enabled)
        : identity_{"anchor-pair-se-v1", 1, std::move(id)}, seed(std::move(s)),
          window(std::move(w)), stitch(std::move(t)), eligible(enabled) {
        single.windows.resize(1);
        single.windows[0].seeds.reserve(1);
    }
    const WorkspaceIdentity &identity() const noexcept override { return identity_; }
    void reset() noexcept override {
        seed->reset();
        window->reset();
        stitch->reset();
    }
    std::unique_ptr<StageWorkspace> seed, window, stitch;
    SeedBatch seeds;
    WindowBatch windows, single;
    CandidateSet trial;
    bool eligible;
};
class Mapper final : public ISingleCandidateMapper {
    ReferenceLease reference_;
    const GenomeReferenceData *genome_;
    std::shared_ptr<const ISeedFinder> seed_;
    std::shared_ptr<const IWindowBuilder> window_;
    std::shared_ptr<const ISingleStitcher> stitch_;
    SingleCandidateMappingConfig config_;
    struct Attempt {
        const Mapper &mapper;
        const SingleMappingRead &read;
        Workspace &workspace;
    };
    static Result<AnchorPairDecision> attempt(void *p, const AnchorPairHit &hit) {
        auto &a = *static_cast<Attempt *>(p);
        auto &w = a.workspace;
        const auto &self = a.mapper;
        auto status = makeAnchorPairWindow(hit, *self.genome_, self.config_.window, w.single);
        if (auto *f = std::get_if<Failure>(&status))
            return *f;
        status =
            self.stitch_->stitchSingle(a.read, w.single, self.reference_->view(),
                                       self.config_.stitch, self.config_.score, *w.stitch, w.trial);
        if (auto *f = std::get_if<Failure>(&status))
            return *f;
        const bool accepted = anchorPairPostcondition(hit, a.read.view(), w.trial);
        if (!accepted)
            w.trial = {};
        return accepted ? AnchorPairDecision::Accept : AnchorPairDecision::Decline;
    }

  public:
    Mapper(ReferenceLease r, std::shared_ptr<const ISeedFinder> s,
           std::shared_ptr<const IWindowBuilder> w, std::shared_ptr<const ISingleStitcher> t,
           SingleCandidateMappingConfig c)
        : reference_(std::move(r)),
          genome_(dynamic_cast<const GenomeReferenceData *>(reference_.get())), seed_(std::move(s)),
          window_(std::move(w)), stitch_(std::move(t)), config_(std::move(c)) {}
    std::string_view backendId() const noexcept override { return "anchor-pair-se-v1"; }
    Result<std::unique_ptr<StageWorkspace>>
    createWorkspace(const WorkspaceBudget &b) const override {
        const auto view = reference_->view();
        auto s = seed_->createWorkspace(config_.limits, b);
        if (auto *e = std::get_if<Failure>(&s))
            return *e;
        auto w = window_->createWorkspace(config_.window, view, config_.limits, b);
        if (auto *e = std::get_if<Failure>(&w))
            return *e;
        auto t = stitch_->createWorkspace(config_.stitch, config_.score, view, config_.limits, b);
        if (auto *e = std::get_if<Failure>(&t))
            return *e;
        return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(
            std::string(view.semantic_id), std::get<std::unique_ptr<StageWorkspace>>(std::move(s)),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(w)),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(t)),
            b.scratch_bytes_max == UINT64_MAX && b.hit_page_size == 128));
    }
    Status mapSingle(const SingleMappingRead &typed, StageWorkspace &base,
                     CandidateSet &out) const override {
        auto &w = static_cast<Workspace &>(base);
        w.reset();
        w.trial = {};
        AnchorPairProbe probe;
        Attempt context{*this, typed, w};
        probe.context = &context;
        probe.callback = attempt;
        struct ClearBorrow {
            AnchorPairProbe &probe;
            ~ClearBorrow() {
                probe.context = nullptr;
                probe.callback = nullptr;
            }
        } clear{probe};
        auto status = w.eligible ? findAnchorPair(*seed_, typed.view(), *w.seed, w.seeds, probe)
                                 : seed_->find(typed.view(), *w.seed, w.seeds);
        if (std::holds_alternative<Failure>(status))
            return status;
        const auto view = reference_->view();
        // Full-read unique has priority. The two-anchor path is still approximate:
        // alternatives omitted here can change selection and NH/HI/MAPQ later.
        if (probe.whole.hit) {
            status = makeFullUniqueWindow(*probe.whole.hit, *genome_, config_.window, w.single);
            if (std::holds_alternative<Failure>(status))
                return status;
            return stitch_->stitchSingle(typed, w.single, view, config_.stitch, config_.score,
                                         *w.stitch, out);
        }
        if (probe.accepted) {
            out = std::move(w.trial);
            return std::monostate{};
        }
        // Rejection has already continued the original query/store loop. Do not
        // restart seeding or publish trial selection/output/statistics effects.
        if (w.seeds.markers.normal_early_stop) {
            out = {};
            out.generation = view.generation;
            out.markers = w.seeds.markers;
            return std::monostate{};
        }
        status = window_->build(typed.view(), w.seeds, view, config_.window, *w.window, w.windows);
        if (std::holds_alternative<Failure>(status))
            return status;
        if (w.windows.markers.normal_early_stop) {
            out = {};
            out.generation = view.generation;
            out.markers = w.windows.markers;
            return std::monostate{};
        }
        return stitch_->stitchSingle(typed, w.windows, view, config_.stitch, config_.score,
                                     *w.stitch, out);
    }
};
} // namespace
Result<std::shared_ptr<const ISingleCandidateMapper>> makeAnchorPairMapper(
    ReferenceLease r, std::shared_ptr<const ISeedFinder> s, std::shared_ptr<const IWindowBuilder> w,
    std::shared_ptr<const ISingleStitcher> t, const SingleCandidateMappingConfig &c,
    const SelectionConfig &select, bool se) {
    auto original = makeFullUniqueMapper(r, s, w, t, c, select, se);
    if (auto *f = std::get_if<Failure>(&original))
        return *f;
    if (std::get<std::shared_ptr<const ISingleCandidateMapper>>(original)->backendId() !=
        "full-unique-se-v1") {
        std::fprintf(
            stderr, "anchor_pair requested=anchor-pair actual=legacy reason=unsupported_binding\n");
        return original;
    }
    std::fprintf(
        stderr, "anchor_pair requested=anchor-pair actual=anchor-pair seed=legacy_byte "
                "window=legacy stitch=legacy true_SE=1 Pmin=32 ratio=1/2 mismatch_max=2 Qmin=14\n");
    return std::shared_ptr<const ISingleCandidateMapper>(
        std::make_shared<Mapper>(std::move(r), std::move(s), std::move(w), std::move(t), c));
}
} // namespace krinon::star2711b
