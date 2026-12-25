#include "single_profile.hpp"
#include "alignment_setup.hpp"

#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>

namespace krinon::star2711b {
using namespace alignment;
namespace {
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

// Workers update these counters on every read. Do not let adjacent workers
// invalidate each other's cache line merely because profiling is enabled.
struct alignas(64) WorkerTiming {
    SingleSamReport values;
};

// Each worker keeps reusable buffers across batches. Preserve the early-stop
// markers even if a read never reaches window building or stitching.
struct ProfileWorker {
    const SingleStageProfile& stages;
    SingleSamReport& timing;
    std::unique_ptr<StageWorkspace> seed_workspace, window_workspace, stitch_workspace, sam_workspace;
    LegacyRandomState random{};
    SeedBatch seeds{};
    WindowBatch windows{};

    ProfileWorker(const SingleStageProfile& profile, SingleSamReport& counters, std::uint32_t seed)
        : stages(profile), timing(counters) {
        const auto& config = stages.mapping;
        seed_workspace = checked(stages.finder.createWorkspace(limits, budget));
        window_workspace =
            checked(stages.builder.createWorkspace(config.window, stages.reference, limits, budget));
        stitch_workspace = checked(
            stages.stitcher.createWorkspace(config.stitch, config.score, stages.reference, limits, budget));
        sam_workspace = checked(stages.projector.createWorkspace(stages.sam, limits, budget));
        random.engine.seed(seed);
    }

    void map(const SingleMappingRead& read, CandidateSet& candidates) {
        auto started = Clock::now();
        checked(stages.finder.find(read.view(), *seed_workspace, seeds));
        timing.seed_seconds += elapsed(started);
        if (seeds.markers.normal_early_stop) {
            candidates.generation = stages.reference.generation;
            candidates.markers = seeds.markers;
            return;
        }

        started = Clock::now();
        checked(stages.builder.build(read.view(), seeds, stages.reference, stages.mapping.window,
                                     *window_workspace, windows));
        timing.window_seconds += elapsed(started);
        if (windows.markers.normal_early_stop) {
            candidates.generation = windows.generation;
            candidates.markers = windows.markers;
            return;
        }

        started = Clock::now();
        checked(stages.stitcher.stitchSingle(read, windows, stages.reference, stages.mapping.stitch,
                                             stages.mapping.score, *stitch_workspace, candidates));
        timing.stitch_seconds += elapsed(started);
    }

    void process(RawFragment& raw, IOutputSink& sink, OutputBatch& output,
                 std::vector<FragmentJunctions>& junctions, std::vector<StatsDelta>& statistics) {
        const auto& config = stages.pipeline;
        // Bound SE FASTQ source constructs mate 0 and its quality.
        auto& mate = *raw.mates[0];
        const auto preparing = Clock::now();
        auto read = prepareSingleFastq(std::move(mate.header), std::move(mate.sequence),
                                       std::move(*mate.quality), raw.id.ordinal, stages.preparation);
        timing.prepare_seconds += elapsed(preparing);
        CandidateSet candidates{};
        map(read.mapping, candidates);
        SelectionResult selected{};
        auto started = Clock::now();
        checked(stages.selector.select(read.mapping.view(), candidates, config.select, random, selected));
        const auto decision = checked(filterRead(read.mapping.view(), candidates, selected, config.filter));
        junctions.push_back(
            checked(collectJunctions(read.mapping.view(), candidates, selected, decision, config.sj)));
        timing.selection_seconds += elapsed(started);
        started = Clock::now();
        auto projected = checked(stages.projector.projectSingle(read, candidates, selected, decision,
                                                                stages.reference, stages.sam, config.select,
                                                                config.stitch, *sam_workspace));
        statistics.push_back(checked(
            deriveStatistics(read.mapping.view(), candidates, selected, decision, projected.disposition)));
        checked(sink.append(output, read.original.id, projected));
        ++timing.reads;
        timing.records += projected.records.size();
        timing.sam_seconds += elapsed(started);
    }
};
} // namespace

std::vector<WorkerAlignmentReduction> SingleStageProfile::run(IReadSource& source, IOutputSink& sink,
                                                              std::span<const std::byte> sam_header,
                                                              unsigned threads, std::uint32_t random_seed,
                                                              SingleSamReport& report) const {
    checked(sink.begin(sam_header));
    const bool concurrent_output = sink.concurrentWrites();
    checked(source.prepareParallel(target_batch_bytes, threads));
    const bool concurrent_input = source.concurrentReads();
    std::vector<WorkerAlignmentReduction> reductions(threads);
    // Each worker owns its workspaces, RNG and reductions. Completed
    // batches submit immediately; only non-concurrent sinks need a lock.
    std::vector<WorkerTiming> timings(threads);
    std::mutex input_mutex, output_mutex, failure_mutex;
    std::atomic<bool> stopped{false};
    std::string error;
    const auto fail = [&](const std::exception& failure) {
        {
            std::lock_guard lock(failure_mutex);
            if (error.empty()) error = failure.what();
            stopped.store(true);
            sink.stopWaiting();
            if (concurrent_input) source.cancel();
        }
    };
    std::vector<std::jthread> workers;
    try {
        workers.reserve(threads);
        for (std::uint32_t worker = 0; worker < threads; ++worker) {
            workers.emplace_back([&, worker] {
                try {
                    auto& timing = timings[worker].values;
                    ProfileWorker state(*this, timing, random_seed * (worker + 1));
                    while (!stopped.load()) {
                        std::optional<ReadBatch> task;
                        if (concurrent_input) {
                            const auto reading = Clock::now();
                            task = checked(source.next(target_batch_bytes));
                            timing.input_read_seconds += elapsed(reading);
                        } else {
                            const auto waiting = Clock::now();
                            std::lock_guard lock(input_mutex);
                            timing.input_wait_seconds += elapsed(waiting);
                            if (stopped.load()) break;
                            const auto reading = Clock::now();
                            task = checked(source.next(target_batch_bytes));
                            timing.input_read_seconds += elapsed(reading);
                        }
                        if (!task) break;
                        const auto previous_records = timing.records;
                        OutputBatch output{task->id, {}};
                        output.barcodes = std::move(task->barcodes);
                        output.worker = worker;
                        if (!task->fragments.empty())
                            output.file_group = task->fragments.front().id.file_group;
                        output.originals = std::move(task->originals);
                        std::vector<FragmentJunctions> batch_junctions;
                        std::vector<StatsDelta> batch_statistics;
                        output.fragments.reserve(task->fragments.size());
                        batch_junctions.reserve(task->fragments.size());
                        batch_statistics.reserve(task->fragments.size());
                        for (auto& raw : task->fragments) {
                            if (stopped.load()) return;
                            state.process(raw, sink, output, batch_junctions, batch_statistics);
                        }
                        const auto writing = Clock::now();
                        if (concurrent_output) {
                            checked(sink.submit(std::move(output)));
                        } else {
                            const auto waiting = Clock::now();
                            std::unique_lock lock(output_mutex);
                            timing.commit_wait_seconds += elapsed(waiting);
                            checked(sink.submit(std::move(output)));
                        }
                        reductions[worker].add(task->id, batch_junctions, batch_statistics,
                                               timing.records - previous_records);
                        timing.sam_seconds += elapsed(writing);
                    }
                } catch (const std::exception& failure) {
                    fail(failure);
                }
            });
        }
    } catch (const std::exception& failure) {
        fail(failure);
    }
    for (auto& worker : workers)
        worker.join();
    if (stopped.load()) {
        source.cancel();
        sink.cancel();
        throw std::runtime_error(error);
    }
    for (const auto& worker_timing : timings) {
        const auto& timing = worker_timing.values;
        report.reads += timing.reads;
        report.records += timing.records;
        report.seed_seconds += timing.seed_seconds;
        report.window_seconds += timing.window_seconds;
        report.stitch_seconds += timing.stitch_seconds;
        report.selection_seconds += timing.selection_seconds;
        report.sam_seconds += timing.sam_seconds;
        report.input_wait_seconds += timing.input_wait_seconds;
        report.commit_wait_seconds += timing.commit_wait_seconds;
        report.prepare_seconds += timing.prepare_seconds;
        report.input_read_seconds += timing.input_read_seconds;
    }

    return reductions;
}
} // namespace krinon::star2711b
