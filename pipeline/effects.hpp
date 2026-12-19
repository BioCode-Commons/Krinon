#pragma once

#include "../splice_junction/interface.hpp"
#include "../reads/raw.hpp"
#include "../sam/model.hpp"
#include "../statistics/interface.hpp"

namespace krinon::star2711b {

struct FragmentEffects {
    FragmentId fragment;
    FragmentJunctions junctions;
    ProjectedOutput output;
    StatsDelta statistics;
    QualityHistogramDelta quality; // Dense counters live only in WorkerStatistics.
    // The prepared read can be consumed by a pipeline. Transfer its original
    // bases only when the BySJout pass requests a retry.
    std::shared_ptr<std::array<RawMate,2>> deferred;
};

} // namespace krinon::star2711b
