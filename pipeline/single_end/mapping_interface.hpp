#pragma once

#include "../../stitching/single_interface.hpp"

#include <memory>
#include "../../common/workspace.hpp"
#include "../../stitching/candidate.hpp"
#include "../../seed_search/interface.hpp"
#include "../../window/interface.hpp"
#include "../../stitching/config.hpp"
#include "../../stitching/score.hpp"
#include "../../common/compatibility_limits.hpp"

namespace krinon::star2711b {

class ISingleCandidateMapper : public IStageKernel {
public:
    virtual ~ISingleCandidateMapper() = default;
    // Returns mapping candidates. The caller owns selection, overlap handling, output, statistics
    // and RNG state.
    virtual Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget&) const = 0;
    virtual Status mapSingle(const SingleMappingRead&, StageWorkspace&, CandidateSet& out) const = 0;
    virtual Status mapSingleTo(const SingleMappingRead& read, StageWorkspace& workspace,
        ISingleWindowSink& sink, bool& mapped) const {
        mapped = false;
        CandidateSet set{};
        auto status = mapSingle(read, workspace, set);
        if (std::holds_alternative<Failure>(status)) return status;
        sink.replay(set);
        mapped = !set.windows.empty();
        return status;
    }
};

struct SingleCandidateMappingConfig {
    WindowConfig window;
    SingleStitchConfig stitch;
    ScoreConfig score;
    CompatibilityLimits limits;
};

Result<std::shared_ptr<const ISingleCandidateMapper>> composeSingleCandidateMapper(
    ReferenceLease, std::shared_ptr<const ISeedFinder>,
    std::shared_ptr<const IWindowBuilder>, std::shared_ptr<const ISingleStitcher>,
    const SingleCandidateMappingConfig&);

} // namespace krinon::star2711b
