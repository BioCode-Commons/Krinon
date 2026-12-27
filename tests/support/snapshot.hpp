#pragma once

// Diagnostic snapshots for comparing mapping stages and replaying fragment inputs.

#include <cstdint>
#include <optional>
#include <string>
#include <variant>
#include <vector>
#include "../../seed_search/delivery.hpp"
#include "../../window/model.hpp"
#include "../../pipeline/single_end/mapping_interface.hpp"
#include "../../pipeline/paired_end/overlap.hpp"
#include "../../pipeline/single_end/result.hpp"
#include "../../pipeline/paired_end/result.hpp"
#include "../../runtime/backend_names.hpp"
#include "../../index/backend.hpp"

namespace krinon::star2711b {

// Compute and trace mutate the supplied private RNG and workspace. Both return the same effects
// and final RNG state. Trace also captures intermediate values. The caller commits files,
// junctions, statistics and quality histograms.
struct StageDifference {
    FragmentId fragment;
    Stage stage;
    enum class Disposition { CompatibilityFailure, Diagnostic, NotComparable } disposition;
    std::string field_path, reference_value, candidate_value;
};
struct SnapshotComparisonPlan {
    enum class Acceptance { EquivalentSeedStreamAndFinalOutput, FinalOutput } acceptance;
    bool compare_native_trace; // Only for a comparable schema and native index representation.
};
struct ReplayIdentity {
    BaselineIdentity baseline;
    std::string input_sha256, reference_semantic_id, config_sha256;
    BackendNames resolved_backends;
    std::string main_mapping_config_sha256;
    std::optional<std::string> merged_mapping_config_sha256;
    SearchIndexIdentity search_index;
    ReferenceGeneration generation;
    std::uint32_t worker;
    BatchId batch;
    std::uint64_t worker_fragment_ordinal;
    RandomSnapshot random_before;
};
struct SeedHitSetSnapshot {
    OccurrenceHandle handle; // Restore with a fresh source ID. Compare logical values.
    std::vector<SeedHit> hits;
    bool complete; // Equivalence requires a complete snapshot.
};
struct SeedBatchSnapshot {
    ReferenceGeneration generation;
    SeedDeliveryContract delivery;
    std::vector<SplitSegment> splits;
    std::vector<Seed> seeds;
    std::vector<SeedHitSetSnapshot> occurrences; // Store the occurrence values by copy.
    std::optional<BackendTrace> native_trace;
    StageMarkers markers;
};
Result<SeedBatchSnapshot> snapshotSeeds(const SeedBatch&, std::optional<std::uint64_t> hit_limit);
struct MappingStageSnapshot {
    SeedBatchSnapshot seeds;
    WindowBatch windows;
    CandidateSet candidates; // Before overlap, selection, and output projection.
};
struct MergedMappingSnapshot {
    MergedPairMapping input;
    MappingStageSnapshot mapping;
};
struct SingleFragmentSnapshot {
    MappingStageSnapshot mapping;
    SingleReadComputation result;
};
struct PairedFragmentSnapshot {
    MappingStageSnapshot mapping;
    std::optional<MergedMappingSnapshot> merged;
    PairedReadComputation result;
};
struct FragmentSnapshot {
    std::uint32_t schema_version;
    ReplayIdentity identity;
    std::variant<SingleFragmentSnapshot, PairedFragmentSnapshot> layout;
    RandomSnapshot random_after;
};
Result<std::vector<StageDifference>> compareSnapshots(
    const FragmentSnapshot& reference, const FragmentSnapshot& candidate,
    const SnapshotComparisonPlan&);

} // namespace krinon::star2711b
