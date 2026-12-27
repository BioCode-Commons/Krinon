#pragma once

// Legacy per-fragment commit interface. The alignment scheduler submits completed batches.

#include <cstdint>
#include <memory>
#include "../pipeline/effects.hpp"
#include "../output/sink.hpp"
#include "../splice_junction/interface.hpp"
#include "../statistics/interface.hpp"

namespace krinon::star2711b {

class WorkerCommitState {
public:
    explicit WorkerCommitState(std::uint32_t worker);
    ~WorkerCommitState();
    WorkerCommitState(const WorkerCommitState&) = delete;
    WorkerCommitState& operator=(const WorkerCommitState&) = delete;
    WorkerJunctions finishJunctions();
    WorkerStatistics statistics() const;
private:
    struct Impl;
    std::unique_ptr<Impl> impl_; // Tracks junctions, statistics and commit progress.
    friend Status commitFragment(FragmentEffects&&, WorkerCommitState&, OutputBatch&);
};
// Move-only submission is enforced by worker state; repeated fragment commits are rejected.
Status commitFragment(FragmentEffects&&, WorkerCommitState&, OutputBatch&);

} // namespace krinon::star2711b
