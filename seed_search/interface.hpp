#pragma once

#include <memory>
#include <string_view>
#include "../common/workspace.hpp"
#include "delivery.hpp"
#include "plan.hpp"
#include "../index/backend.hpp"
#include "../reads/model.hpp"
#include "../common/compatibility_limits.hpp"

namespace krinon::star2711b {

class ISeedFinder : public IStageKernel {
public:
    virtual ~ISeedFinder() = default;
    virtual const SeedDeliveryContract& outputContract() const noexcept = 0;
    virtual Result<std::unique_ptr<StageWorkspace>> createWorkspace(
        const CompatibilityLimits&, const WorkspaceBudget&) const = 0;
    // Reference and SeedSearchPlan were frozen at bind(); they cannot change per call.
    // Caller supplies this finder's workspace and a prepared MappingRead.
    virtual Status find(const MappingRead&, StageWorkspace&, SeedBatch& out) const = 0;
    // Only krinon-window-v1 may consume this reduced stream. An ordinary
    // finder still delivers every seed, irrespective of the window bin size.
    virtual Status findForPairedWindows(const MappingRead& read, StageWorkspace& workspace,
                                        SeedBatch& out, unsigned /*bin_bits*/) const {
        return find(read, workspace, out);
    }
    // Only for a mapper using the default single-end window/selection rules.
    // A finder may omit seeds proved redundant before window construction.
    // find() still returns the complete stream for all other consumers.
    virtual Status findForSingleWindows(const MappingRead& read, StageWorkspace& workspace,
                                        SeedBatch& out) const {
        return find(read, workspace, out);
    }
};
class ISeedAlgorithmFactory {
public:
    virtual ~ISeedAlgorithmFactory() = default;
    virtual std::string_view algorithmId() const noexcept = 0;
    // Native index capabilities plus adapter behavior determine the delivered contract.
    virtual Result<std::shared_ptr<const ISeedFinder>> bind(
        SearchIndexLease, ReferenceLease, std::shared_ptr<const SeedSearchPlan>) const = 0;
};

} // namespace krinon::star2711b
