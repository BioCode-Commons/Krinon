#include "pipeline.hpp"
#include "../../sam/original_coordinates.hpp"
#include "../../chimeric/detector.hpp"
#include "selection_memo.hpp"
#include <chrono>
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

struct MemoScratch {
    resolved_detail::ValueBuffer bytes;
    resolved_detail::Resolved decoded;
};

class SinglePipelineWorkspace final : public StageWorkspace {
public:
    SinglePipelineWorkspace(std::string semantic_id,
        std::unique_ptr<StageWorkspace> mapper_workspace,
        std::unique_ptr<StageWorkspace> sam_workspace)
        : identity_{"star-2.7.11b-single-pipeline-v1", 1,
                    std::move(semantic_id)},
          mapper(std::move(mapper_workspace)), sam(std::move(sam_workspace)) {}
    const WorkspaceIdentity& identity() const noexcept override {
        return identity_;
    }
    void reset() noexcept override {
        mapper->reset();
        sam->reset();
    }
    std::unique_ptr<StageWorkspace> mapper, sam;
    std::unique_ptr<MemoScratch> scratch;
private:
    WorkspaceIdentity identity_;
};

Result<FragmentEffects> finalizeEffects(const PreparedSingleRead& read,
    const CandidateSet& raw, const SelectionResult& hits,
    const FilterDecision& filtered, const ReferenceView& source,
    const SinglePipelineConfig& config, const ISingleSamProjector& projector,
    StageWorkspace& workspace, bool collect_quality) {
    const auto& mapping = read.mapping.view();
    struct Converted { CandidateSet candidates; SelectionResult selection; FilterDecision decision; };
    std::optional<Converted> converted;
    if (config.coordinates && !hits.ordered.empty()) {
        auto& c=converted.emplace();
        config.coordinates->project(raw,hits,config.select,c.candidates,c.selection,c.decision);
        if (filtered.mapping==MappingClass::Unmapped) c.decision=filtered;
    }
    const auto& candidates=converted ? converted->candidates : raw;
    const auto& selection=converted ? converted->selection : hits;
    const auto& decision=converted ? converted->decision : filtered;
    const auto reference=config.coordinates ? config.coordinates->reference() : source;
    auto junctions = collectJunctions(mapping, candidates, selection, decision, config.sj);
    if (const auto* failure = std::get_if<Failure>(&junctions)) return *failure;
    if (std::get<FragmentJunctions>(junctions).defer) {
        auto deferred=std::make_shared<std::array<RawMate,2>>();
        (*deferred)[0]=read.original.mate;
        return FragmentEffects{read.original.id,std::get<FragmentJunctions>(std::move(junctions)),
            {},{},{},std::move(deferred)};
    }
    auto output = projector.projectSingle(read, candidates, selection,
        decision, reference, config.sam, config.select, config.stitch, workspace);
    if (const auto* failure = std::get_if<Failure>(&output)) return *failure;
    bool found=false;
    if (config.chim) found=config.chim->detect(
        mapping,read.output_name,candidates,selection,decision,read.original.id,std::get<ProjectedOutput>(output),
        {&read,nullptr,&projector,nullptr,workspace});
    auto statistics = deriveStatistics(mapping, candidates, selection,
        decision, std::get<ProjectedOutput>(output).disposition);
    if (const auto* failure = std::get_if<Failure>(&statistics)) return *failure;
    std::get<StatsDelta>(statistics).chimeric=found;
    if (std::get<ProjectedOutput>(output).disposition.chimeric)
        std::get<FragmentJunctions>(junctions).ordered.clear();
    const std::array<std::string_view, 1> qualities{read.quality_for_output};
    return FragmentEffects{read.original.id,
        std::get<FragmentJunctions>(std::move(junctions)),
        std::get<ProjectedOutput>(std::move(output)),
        std::get<StatsDelta>(std::move(statistics)),
        collect_quality ? deriveQualityHistogram(qualities) : QualityHistogramDelta{}};
}

class SingleReadPipeline final : public ISingleReadPipeline {
public:
    SingleReadPipeline(ReferenceLease reference, SingleKernelBundle bundle,
        SinglePipelineConfig config, bool collect_quality, bool memoize)
        : reference_(std::move(reference)), bundle_(std::move(bundle)),
          config_(std::move(config)), collect_quality_(collect_quality),
          semantic_id_(reference_->view().semantic_id),
          memo_(memoize ? std::make_unique<SelectionMemo>() : nullptr) {}

    std::string_view backendId() const noexcept override {
        return "star-2.7.11b-single-pipeline-v1";
    }

    Result<std::unique_ptr<StageWorkspace>> createWorkspace(
        const WorkspaceBudget& budget) const override {
        auto mapper = bundle_.mapper->createWorkspace(budget);
        if (const auto* failure = std::get_if<Failure>(&mapper)) return *failure;
        auto sam = bundle_.sam->createWorkspace(config_.sam,
                                                config_.limits, budget);
        if (const auto* failure = std::get_if<Failure>(&sam)) return *failure;
        auto workspace = std::make_unique<SinglePipelineWorkspace>(semantic_id_,
            std::get<std::unique_ptr<StageWorkspace>>(std::move(mapper)),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(sam)));
        if (memo_) workspace->scratch = std::make_unique<MemoScratch>();
        return std::unique_ptr<StageWorkspace>(std::move(workspace));
    }

    Result<FragmentEffects> computeSingle(PreparedSingleRead&& read,
        StageWorkspace& workspace, LegacyRandomState& random) const override {
        if (!memo_) {
            auto result = traceSingle(std::move(read), workspace, random);
            if (auto* failure = std::get_if<Failure>(&result)) return *failure;
            return std::move(std::get<SingleReadComputation>(result).effects);
        }
        CandidateSet candidates{};
        SelectionResult selection{};
        FilterDecision decision{};

        auto& stages = static_cast<SinglePipelineWorkspace&>(workspace);
        auto& scratch = *stages.scratch;
        const auto key = SelectionMemo::key(read.mapping.view());
        if (const auto size = memo_->lookup(key, scratch.bytes)) {
            auto& saved = scratch.decoded;
            if (!resolved_detail::decode(std::span(scratch.bytes).first(size), saved))
                return pipelineError("invalid reusable single-end selection", read.original.id);
            stages.sam->reset();
            return finalizeEffects(read, saved.candidates, saved.selection, saved.decision,
                reference_->view(), config_, *bundle_.sam, *stages.sam, collect_quality_);
        }
        // Admission uses the fresh computation cost. Cheap reads would
        // otherwise evict much more expensive repeated sequences.
        const auto started = std::chrono::steady_clock::now();
        auto effects = run(read, workspace, random, candidates, selection, decision, collect_quality_);
        if (std::chrono::steady_clock::now() - started >= std::chrono::microseconds(14) &&
            !std::holds_alternative<Failure>(effects)) {
            const auto encoded = resolved_detail::encode(candidates, selection, decision, scratch.bytes);
            if (encoded.reason == resolved_detail::EncodeReason::Success)
                memo_->insert(key, std::span(scratch.bytes).first(encoded.size));
        }
        return effects;
    }

    Result<SingleReadComputation> traceSingle(PreparedSingleRead&& read,
        StageWorkspace& workspace, LegacyRandomState& random) const override {
        CandidateSet candidates{};
        SelectionResult selection{};
        FilterDecision decision{};
        auto effects = run(read, workspace, random, candidates, selection, decision, true);
        if (const auto* failure = std::get_if<Failure>(&effects)) return *failure;
        return SingleReadComputation{std::move(read), std::move(candidates),
            std::move(selection), decision, std::get<FragmentEffects>(std::move(effects))};
    }

private:
    Result<FragmentEffects> run(const PreparedSingleRead& read,
        StageWorkspace& workspace, LegacyRandomState& random,
        CandidateSet& candidates, SelectionResult& selection,
        FilterDecision& decision, bool collect_quality) const {
        auto* stages = static_cast<SinglePipelineWorkspace*>(&workspace);
        stages->reset();
        const auto& mapping = read.mapping.view();
        if (auto status = bundle_.mapper->mapSingle(read.mapping,
                *stages->mapper, candidates);
            std::holds_alternative<Failure>(status))
            return std::get<Failure>(std::move(status));
        if (auto status = bundle_.selection->select(mapping, candidates,
                config_.select, random, selection);
            std::holds_alternative<Failure>(status))
            return std::get<Failure>(std::move(status));
        auto filtered = filterRead(mapping, candidates, selection, config_.filter);
        if (const auto* failure = std::get_if<Failure>(&filtered)) return *failure;
        decision = std::get<FilterDecision>(std::move(filtered));
        return finalizeEffects(read, candidates, selection, decision, reference_->view(),
            config_, *bundle_.sam, *stages->sam, collect_quality);
    }

    ReferenceLease reference_;
    SingleKernelBundle bundle_;
    SinglePipelineConfig config_;
    bool collect_quality_;
    std::string semantic_id_;
    std::unique_ptr<SelectionMemo> memo_;
};

Result<std::shared_ptr<const ISingleReadPipeline>> compose(
    ReferenceLease reference, SingleKernelBundle bundle,
    const SinglePipelineConfig& config, bool collect_quality, bool memoize = false) {
    if (!reference || !bundle.mapper || !bundle.selection || !bundle.sam)
        return pipelineError("single pipeline needs reference, mapper, selection and SAM kernels");
    if (!reference->view().metadata || !reference->view().sequence)
        return pipelineError("single pipeline needs a complete reference view");
    return std::shared_ptr<const ISingleReadPipeline>(
        std::make_shared<SingleReadPipeline>(std::move(reference),
                                             std::move(bundle), config, collect_quality, memoize));
}

} // namespace

Result<std::shared_ptr<const ISingleReadPipeline>> composeSinglePipeline(
    ReferenceLease reference, SingleKernelBundle bundle,
    const SinglePipelineConfig& config) {
    return compose(std::move(reference), std::move(bundle), config, true);
}

Result<std::shared_ptr<const ISingleReadPipeline>> composeMemoizedFastqPipeline(
    ReferenceLease reference, SingleKernelBundle bundle, const SinglePipelineConfig& config) {
    if (config.select.outMultimapperOrder != "Old_2.4")
        return pipelineError("selection reuse requires deterministic multimapper order");
    return compose(std::move(reference), std::move(bundle), config, true, true);
}

} // namespace krinon::star2711b
