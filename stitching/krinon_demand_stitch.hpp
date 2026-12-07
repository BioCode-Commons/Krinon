#pragma once
#include "krinon_stitch.hpp"
#include "krinon_state.hpp"
namespace krinon::star2711b {
Result<std::shared_ptr<const ISingleStitcher>> makeKrinonDemandSingleStitcher(ReferenceLease);
namespace krinon_demand {
struct LeftFlank {
    std::uint64_t scanned = 0, remaining = krinon_stitch::absent;
    std::int64_t score = 0, peak = 0;
};
struct Statistics {
    std::uint64_t paths=0, coarse_rejected=0, flank_rejected=0, no_incumbent=0, sj_survived=0;
    std::uint64_t built_rows=0, unbuilt_rows=0, flank_characters=0, flank_ns=0;
    std::uint64_t peak_success=0, peak_deferred=0, peak_exceptional=0, peak_history=0;
};
// The caller has proved the SE, geometry and integer envelope. No unsigned subtraction
// is performed until its bounds have been checked by applicableInput().
std::int64_t pathUpper(const krinon_stitch::PathState&, std::uint64_t read_length,
    std::size_t seed_count, Score positive_sj_bonus, std::int64_t left_upper);
std::int64_t tightenLeft(const krinon_stitch::TransitionEngine&, const krinon_stitch::PathState&,
    LeftFlank&, std::int64_t needed_peak, std::uint64_t* scanned = nullptr);
bool applicableScore(const ScoreConfig&, const StitchCommonConfig&);
bool applicableInput(const GenomeReferenceData&, const MappingRead&, const WindowBatch&, const ScoreConfig&);
// Bounded test-only observer, installed by the caller; production leaves it null.
struct Event { enum Kind { Window, Path, Rejected, Row, Finished, Expanded } kind;std::uint32_t seed;std::uint64_t detail; };
using Observer = void (*)(const Event&);
extern thread_local Observer observer;
bool activeWorkspace(const StageWorkspace&);
std::optional<std::array<Score,2>> mateScores(const StageWorkspace&);
}
}
