#include "pipeline.hpp"
#include "../../sam/original_coordinates.hpp"
#include "chimeric_candidates.hpp"
#include "../../chimeric/detector.hpp"
#include "../../statistics/interface.hpp"

#include <array>
#include <utility>

namespace krinon::star2711b {
namespace {

Failure pipelineError(std::string message,
    std::optional<FragmentId> fragment = {}) {
    return Failure{ErrorKind::Config, Stage::Plan, fragment, 1,
                   std::move(message)};
}

struct PairSelection {
    CandidateSet candidates;
    SelectionResult selection;
    FilterDecision decision;
    bool projected_pair=false;
};

class PairedPipelineWorkspace final : public StageWorkspace {
public:
    PairedPipelineWorkspace(std::string semantic_id,
        std::unique_ptr<StageWorkspace> mapper_workspace,
        std::unique_ptr<StageWorkspace> sam_workspace,
        std::unique_ptr<StageWorkspace> overlap_workspace)
        : identity_{"star-2.7.11b-paired-pipeline-v1", 1,
                    std::move(semantic_id)},
          mapper(std::move(mapper_workspace)), sam(std::move(sam_workspace)),
          overlap(std::move(overlap_workspace)) {}
    const WorkspaceIdentity& identity() const noexcept override {
        return identity_;
    }
    void reset() noexcept override {
        previous.clear();
        // A deferred overlap refinement reads best before mapping the pair.
        saved.candidates.best.reset();
        mapper->reset();
        sam->reset();
        if (overlap) overlap->reset();
    }
    std::unique_ptr<StageWorkspace> mapper, sam, overlap;
    std::vector<BaseCode> previous;
    PairSelection saved{};
private:
    WorkspaceIdentity identity_;
};

class PairedReadPipeline final : public IPairedReadPipeline {
public:
    PairedReadPipeline(ReferenceLease reference, PairedKernelBundle bundle,
        PairedPipelineConfig config, bool memoize)
        : reference_(std::move(reference)), bundle_(std::move(bundle)),
          config_(std::move(config)),
          semantic_id_(reference_->view().semantic_id),
          merge_first_(config_.overlap.peOverlapNbasesMin &&
                       bundle_.overlap->canRefineBeforePairMapping()),
          memoize_(memoize) {}

    std::string_view backendId() const noexcept override {
        return "star-2.7.11b-paired-pipeline-v1";
    }

    Result<std::unique_ptr<StageWorkspace>> createWorkspace(
        const WorkspaceBudget& budget) const override {
        auto mapper = bundle_.mapper->createWorkspace(budget);
        if (const auto* failure = std::get_if<Failure>(&mapper)) return *failure;
        auto sam = bundle_.sam->createWorkspace(config_.sam,
                                                config_.limits, budget);
        if (const auto* failure = std::get_if<Failure>(&sam)) return *failure;
        std::unique_ptr<StageWorkspace> overlap;
        if (config_.overlap.peOverlapNbasesMin != 0) {
            auto made = bundle_.overlap->createWorkspace(config_.overlap,
                *bundle_.merged_single_mapper, config_.limits, budget);
            if (const auto* failure = std::get_if<Failure>(&made)) return *failure;
            overlap = std::get<std::unique_ptr<StageWorkspace>>(std::move(made));
        }
        return std::unique_ptr<StageWorkspace>(
            std::make_unique<PairedPipelineWorkspace>(semantic_id_,
                std::get<std::unique_ptr<StageWorkspace>>(std::move(mapper)),
                std::get<std::unique_ptr<StageWorkspace>>(std::move(sam)),
                std::move(overlap)));
    }

    Result<FragmentEffects> computePair(PreparedReadPair&& read,
        StageWorkspace& workspace, LegacyRandomState& random) const override {
        auto& stages = static_cast<PairedPipelineWorkspace&>(workspace);
        OverlapState overlap{};
        if (!memoize_) {
            PairSelection result{};
            return runPair(read, stages, random, false, overlap, result);
        }
        // The spacer distinguishes different splits of identical concatenated
        // bases. FASTQ preparation always emits it, so an empty key is invalid.
        const auto& sequence = read.mapping.view().encoded[0];
        if (stages.previous == sequence) {
            stages.sam->reset();
            return finalizeEffects(read, stages.saved, *stages.sam);
        }
        // Fill the worker's only entry directly. Publish the key only after
        // success and discard any diagnostics carrying the old fragment ID.
        auto effects = runPair(read, stages, random, false, overlap, stages.saved);
        if (!std::holds_alternative<Failure>(effects)) {
            stages.saved.candidates.markers = {};
            stages.previous = sequence;
        }
        return effects;
    }

    Result<PairedReadComputation> tracePair(PreparedReadPair&& read,
        StageWorkspace& workspace, LegacyRandomState& random) const override {
        auto& stages = static_cast<PairedPipelineWorkspace&>(workspace);
        OverlapState overlap{};
        PairSelection result{};
        auto effects = runPair(read, stages, random, true, overlap, result);
        if (const auto* failure = std::get_if<Failure>(&effects)) return *failure;
        return PairedReadComputation{std::move(read), std::move(result.candidates),
            overlap, std::move(result.selection), result.decision,
            std::get<FragmentEffects>(std::move(effects))};
    }

private:
    Result<FragmentEffects> runPair(const PreparedReadPair& read,
        PairedPipelineWorkspace& stages, LegacyRandomState& random, bool trace,
        OverlapState& overlap, PairSelection& result) const {
        stages.reset();
        const auto& mapping = read.mapping.view();
        auto& [candidates, selection, decision, projected_pair] = result;
        const auto map_pair = [&] {
            return bundle_.mapper->mapPair(read.mapping, *stages.mapper, candidates);
        };
        // Only traces need the original PE score to reproduce STAR's peOv.yes.
        // A successful SE mapping replaces PE unconditionally in normal output.
        const bool defer_pair = merge_first_ && !trace;
        if (!defer_pair) {
            if (auto status = map_pair(); std::holds_alternative<Failure>(status))
                return std::get<Failure>(std::move(status));
        }
        std::optional<ChimericCandidates> observed;
        if (config_.overlap.peOverlapNbasesMin != 0) {
            const ISingleCandidateMapper* source=bundle_.merged_single_mapper.get();
            if (config_.chim) source=&observed.emplace(*source);
            if (auto status = bundle_.overlap->refinePair(read.mapping,
                    reference_->view(), config_.overlap, config_.score,
                    *source, *stages.overlap,
                    candidates, overlap);
                std::holds_alternative<Failure>(status))
                return std::get<Failure>(std::move(status));
        }
        if (defer_pair && !overlap.replaced) {
            if (auto status = map_pair(); std::holds_alternative<Failure>(status))
                return std::get<Failure>(std::move(status));
        }
        if (auto status = bundle_.selection->select(mapping, candidates,
                config_.select, random, selection);
            std::holds_alternative<Failure>(status))
            return std::get<Failure>(std::move(status));
        auto filtered = filterRead(mapping, candidates, selection, config_.filter);
        if (const auto* failure = std::get_if<Failure>(&filtered)) return *failure;
        decision = std::get<FilterDecision>(std::move(filtered));
        projected_pair=overlap.replaced;
        return finalizeEffects(read, result, *stages.sam,
            projected_pair && observed ? &*observed : nullptr,overlap.mate_starts_in_merged);
    }

    Result<FragmentEffects> finalizeEffects(const PreparedReadPair& read,
        const PairSelection& result, StageWorkspace& sam,
        const ChimericCandidates* observed=nullptr,std::array<std::uint64_t,2> starts={}) const {
        const auto& mapping = read.mapping.view();
        std::optional<PairSelection> converted;
        if (config_.coordinates && !result.selection.ordered.empty()) {
            auto& c=converted.emplace();
            config_.coordinates->project(result.candidates,result.selection,config_.select,
                                         c.candidates,c.selection,c.decision);
            if (result.decision.mapping==MappingClass::Unmapped) c.decision=result.decision;
            c.projected_pair=result.projected_pair;
        }
        const auto& [candidates, selection, decision, projected_pair] = converted ? *converted : result;
        auto junctions = collectJunctions(mapping, candidates, selection,
                                           decision, config_.sj);
        if (const auto* failure = std::get_if<Failure>(&junctions)) return *failure;
        if (std::get<FragmentJunctions>(junctions).defer) {
            auto deferred=std::make_shared<std::array<RawMate,2>>();
            *deferred=read.original.mates;
            return FragmentEffects{read.original.id,std::get<FragmentJunctions>(std::move(junctions)),
                {},{},{},std::move(deferred)};
        }
        auto output = bundle_.sam->projectPair(read, candidates, selection,
            decision, config_.coordinates ? config_.coordinates->reference() : reference_->view(),
            config_.sam, config_.select,
            config_.stitch, sam);
        if (const auto* failure = std::get_if<Failure>(&output)) return *failure;
        std::get<ProjectedOutput>(output).projected_pair=projected_pair;
        bool found=false;
        if (config_.chim) {
            const bool merged=observed && observed->candidates.candidates.size()>=2;
            found=config_.chim->detect(
                merged ? observed->merged : mapping,read.output_name,
                observed ? observed->candidates : candidates,selection,decision,
                read.original.id,std::get<ProjectedOutput>(output),
                {nullptr,&read,nullptr,bundle_.sam.get(),sam,starts},
                projected_pair ? mapping.budget.biological_bases : 0);
        }
        auto statistics = deriveStatistics(mapping, candidates, selection,
            decision, std::get<ProjectedOutput>(output).disposition);
        if (const auto* failure = std::get_if<Failure>(&statistics)) return *failure;
        std::get<StatsDelta>(statistics).chimeric=found;
        if (std::get<ProjectedOutput>(output).disposition.chimeric)
            std::get<FragmentJunctions>(junctions).ordered.clear();
        const std::array<std::string_view, 2> qualities{
            read.quality_for_output[0], read.quality_for_output[1]};
        return FragmentEffects{read.original.id,
            std::get<FragmentJunctions>(std::move(junctions)),
            std::get<ProjectedOutput>(std::move(output)),
            std::get<StatsDelta>(std::move(statistics)),
            deriveQualityHistogram(qualities)};
    }

    ReferenceLease reference_;
    PairedKernelBundle bundle_;
    PairedPipelineConfig config_;
    std::string semantic_id_;
    bool merge_first_, memoize_;
};

Result<std::shared_ptr<const IPairedReadPipeline>> compose(
    ReferenceLease reference, PairedKernelBundle bundle,
    const PairedPipelineConfig& config, bool memoize) {
    if (!reference || !bundle.mapper || !bundle.selection || !bundle.sam)
        return pipelineError("paired pipeline needs reference, mapper, selection and SAM kernels");
    if (!reference->view().metadata || !reference->view().sequence)
        return pipelineError("paired pipeline needs a complete reference view");
    if (config.overlap.peOverlapNbasesMin != 0 &&
        (!bundle.overlap || !bundle.merged_single_mapper))
        return pipelineError("paired overlap needs refiner and merged-read mapper");
    return std::shared_ptr<const IPairedReadPipeline>(
        std::make_shared<PairedReadPipeline>(std::move(reference),
                                             std::move(bundle), config, memoize));
}

} // namespace

Result<std::shared_ptr<const IPairedReadPipeline>> composePairedPipeline(
    ReferenceLease reference, PairedKernelBundle bundle,
    const PairedPipelineConfig& config) {
    return compose(std::move(reference), std::move(bundle), config, false);
}

Result<std::shared_ptr<const IPairedReadPipeline>> composeMemoizedPairedFastqPipeline(
    ReferenceLease reference, PairedKernelBundle bundle,
    const PairedPipelineConfig& config) {
    if (config.select.outMultimapperOrder != "Old_2.4")
        return pipelineError("paired selection reuse requires deterministic multimapper order");
    return compose(std::move(reference), std::move(bundle), config, true);
}

} // namespace krinon::star2711b
