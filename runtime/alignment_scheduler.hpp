#pragma once

#include "../pipeline/effects.hpp"

#include "../reads/raw.hpp"
#include "../output/sink.hpp"
#include "../splice_junction/interface.hpp"
#include "../common/workspace.hpp"

#include <functional>

namespace krinon::star2711b {

struct ParallelAlignReport {
    std::uint64_t fragments = 0, sam_records = 0;
};

// A worker keeps input fragments until it finishes this batch. Barcode and
// original-read storage follow the output, including through deferred writes.
struct CompletedBatch {
    OutputBatch output;
    std::vector<FragmentJunctions> junctions;
    std::vector<StatsDelta> statistics;
    std::uint64_t sam_records = 0;

    CompletedBatch(ReadBatch& input, unsigned worker);
};

// Each worker accumulates results while mapping and writing concurrently. Finalization restores
// junction observation order.
struct WorkerAlignmentReduction {
    struct JunctionBatch {
        BatchId id;
        std::vector<JunctionObservation> observations;
    };
    WorkerStatistics statistics{};
    ParallelAlignReport report;
    std::vector<JunctionBatch> batches;
    void add(BatchId, std::vector<FragmentJunctions>&, std::span<const StatsDelta>,
             std::uint64_t sam_records);
};
Result<ParallelAlignReport> finishConcurrentAlignment(
    std::span<WorkerAlignmentReduction>, IOutputSink&, const SjOutputConfig&,
    const ReferenceMetadata&);

using WorkspaceFactory = std::function<Result<std::unique_ptr<StageWorkspace>>()>;
using FragmentComputer = std::function<Result<FragmentEffects>(
    RawFragment&&, StageWorkspace&, LegacyRandomState&)>;

// Submit batches as soon as they finish. A writer mutex protects serial sinks. Reduce junction
// observations after the workers join so mapping and output can proceed independently.
Result<ParallelAlignReport> runParallelAlignment(
    IReadSource&, IOutputSink&, std::span<const std::byte> sam_header,
    const SjOutputConfig&, const ReferenceMetadata&, std::uint32_t threads,
    std::uint64_t target_batch_bytes, WorkspaceFactory, FragmentComputer, std::uint32_t random_seed=777);

} // namespace krinon::star2711b
