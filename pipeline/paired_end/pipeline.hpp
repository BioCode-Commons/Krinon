#pragma once

#include <memory>
#include "mapping_interface.hpp"
#include "../single_end/mapping_interface.hpp"
#include "overlap.hpp"
#include "../../selection/interface.hpp"
#include "../../sam/paired_projector.hpp"
#include "result.hpp"
#include "../effects.hpp"
#include "../../splice_junction/config.hpp"

namespace krinon::star2711b {
namespace chimeric { class Detector; }
class OriginalCoordinates;

struct PairedKernelBundle {
    std::shared_ptr<const IPairedCandidateMapper> mapper;
    std::shared_ptr<const ISingleCandidateMapper> merged_single_mapper;
    std::shared_ptr<const IPairedOverlapRefiner> overlap;
    std::shared_ptr<const IAlignmentSelector> selection;
    std::shared_ptr<const IPairedSamProjector> sam;
};

struct PairedPipelineConfig {
    SelectionConfig select;
    ReadFilterConfig filter;
    SjOutputConfig sj;
    PairedSamConfig sam;
    PairedStitchConfig stitch;
    OverlapConfig overlap;
    ScoreConfig score;
    CompatibilityLimits limits;
    chimeric::Detector* chim=nullptr;
    const OriginalCoordinates* coordinates=nullptr;
};

class IPairedReadPipeline : public IStageKernel {
public:
    virtual ~IPairedReadPipeline() = default;
    virtual Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget&) const = 0;
    virtual Result<FragmentEffects> computePair(
        PreparedReadPair&&, StageWorkspace&, LegacyRandomState&) const = 0;
    virtual Result<PairedReadComputation> tracePair(
        PreparedReadPair&&, StageWorkspace&, LegacyRandomState&) const = 0;
};

Result<std::shared_ptr<const IPairedReadPipeline>> composePairedPipeline(
    ReferenceLease, PairedKernelBundle, const PairedPipelineConfig&);

// Only for the native deterministic FASTQ kernels with preparePairedFastq.
// Every mapping input other than the fragment ID is determined by encoded[0].
Result<std::shared_ptr<const IPairedReadPipeline>> composeMemoizedPairedFastqPipeline(
    ReferenceLease, PairedKernelBundle, const PairedPipelineConfig&);

} // namespace krinon::star2711b
