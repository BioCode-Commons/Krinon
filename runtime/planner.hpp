#pragma once

// The CLI assembles each read layout in runSingleSam or runPairedSam.

#include <memory>
#include "plan.hpp"

namespace krinon::star2711b {

class SinglePassPlanner {
public:
    explicit SinglePassPlanner(std::shared_ptr<const IExecutionAssembler>);
    // The legacy planner returns a configuration error at Stage::Plan.
    Result<PlanningDecision> prepare(const RunRequest&, IReferenceService&,
        IIndexBackend&);
private:
    std::shared_ptr<const IExecutionAssembler> assembler_; // Explicit registry/composition owner.
};

} // namespace krinon::star2711b
