#pragma once

#include "../common/workspace.hpp"
#include "candidate.hpp"
#include "../reads/model.hpp"
#include "../window/model.hpp"
#include "../reference/view.hpp"
#include "config.hpp"
#include "score.hpp"
#include "../common/compatibility_limits.hpp"
#include <cstddef>

namespace krinon::star2711b {

// The candidate is borrowed for this call. Each finalized window emits
// indices 0..count-1 in its retained order. Commit the projected read only
// after a successful return with mapped=true: a zero best score discards it.
class ISingleWindowSink {
public:
    virtual ~ISingleWindowSink() = default;
    virtual void accept(const AlignmentCandidate&, std::size_t index, std::size_t count) = 0;
    void replay(const CandidateSet& set) {
        for (const auto& w : set.windows)
            for (std::size_t i = 0; i < w.ordered.size(); ++i)
                accept(set.candidates[w.ordered[i].value], i, w.ordered.size());
    }
};

class ISingleStitcher : public IStageKernel {
public:
    virtual ~ISingleStitcher() = default;
    virtual Result<std::unique_ptr<StageWorkspace>> createWorkspace(
        const SingleStitchConfig&, const ScoreConfig&, const ReferenceView&,
        const CompatibilityLimits&, const WorkspaceBudget&) const = 0;
    // Inputs/reference/config/workspace must belong to the same bound composition.
    virtual Status stitchSingle(const SingleMappingRead&, const WindowBatch&, const ReferenceView&,
        const SingleStitchConfig&, const ScoreConfig&, StageWorkspace&, CandidateSet& out) const = 0;
    virtual Status stitchSingleTo(const SingleMappingRead& read, const WindowBatch& windows,
        const ReferenceView& view, const SingleStitchConfig& config, const ScoreConfig& score,
        StageWorkspace& workspace, ISingleWindowSink& sink, bool& mapped) const {
        mapped = false;
        CandidateSet set{};
        auto status = stitchSingle(read, windows, view, config, score, workspace, set);
        if (std::holds_alternative<Failure>(status)) return status;
        sink.replay(set);
        mapped = !set.windows.empty();
        return status;
    }
};

} // namespace krinon::star2711b
