#include "../pipeline/single_end/splice_pair.hpp"
#include "defaults.hpp"
#include "../pipeline/single_end/interleaved_pipeline.hpp"
#include "../pipeline/single_end/candidate_reuse.hpp"
#include "../pipeline/single_end/full_unique.hpp"
#include "../pipeline/single_end/anchor_unique.hpp"
#include "../pipeline/single_end/anchor_pair.hpp"
#include "../pipeline/single_end/resolved_reuse.hpp"
#include <cstdlib>
#include <iostream>
#include <cstdio>
#include "../reads/fastq_prepare.hpp"
#include "../splice_junction/table_writer.hpp"
#include "single_alignment.hpp"
#include "../seed_search/star_search.hpp"
#include "../window/star_window.hpp"
#include "../stitching/single_stitch.hpp"
#include "../pipeline/single_end/mapping_interface.hpp"
#include "../selection/star_select.hpp"
#include "../sam/star_single.hpp"
#include "../pipeline/single_end/pipeline.hpp"
#include "../output/sink.hpp"
#include "../splice_junction/star_junction.hpp"
#include "../statistics/interface.hpp"
#include "alignment_scheduler.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <chrono>
#include <atomic>
#include <mutex>
#include <thread>
#include <utility>

namespace krinon::star2711b {
namespace {

// Workers update these counters on every read. Do not let adjacent workers
// invalidate each other's cache line merely because profiling is enabled.
struct alignas(64) WorkerTiming { SingleSamReport values; };

template<class T> T checked(Result<T> value) {
    if (std::holds_alternative<Failure>(value))
        throw std::runtime_error(std::get<Failure>(value).message);
    return std::get<T>(std::move(value));
}

void checked(Status value) {
    if (std::holds_alternative<Failure>(value))
        throw std::runtime_error(std::get<Failure>(value).message);
}

} // namespace

Result<SingleSamReport> runSingleSam(const SingleSamOptions& options) {
    try {
        const auto interleave_mode=checked(seInterleaveFromEnvironment());
        if (options.threads == 0 || options.threads > 256)
            throw std::runtime_error("invalid worker count");
        if (options.outSAMorder != "Paired")
            throw std::runtime_error("input-order output has been removed; use Paired");
        checked(requireAvailableStitchBackend(options.mapping_backends.stitch));
        const auto job_started = std::chrono::system_clock::now();
        const bool profile = options.profile_stages;
        using Clock = std::chrono::steady_clock;
        const auto elapsed = [](Clock::time_point start) {
            return std::chrono::duration<double>(Clock::now()-start).count();
        };
        SingleSamReport report{};
        auto initialization_started=Clock::now();
        auto reference=checked(loadGenomeReference(options.genome_dir));
        report.reference_load_seconds=elapsed(initialization_started);
        SuffixArrayIndexBackend backend({}, options.mapping_backends.seed != "krinon");
        SearchIndexRequest request{"krinon-sa",options.genome_dir/"index.sa",{}};
        initialization_started=Clock::now();
        auto index = checked(backend.load(request, reference));
        report.index_load_seconds = elapsed(initialization_started);
        const SeedDeliveryContract delivery{SeedContract::Star2711bEquivalent,
            HitOrder::Star2711b, true, true, true, 1,
            std::string(star_seed_search_domain)};
        const auto seed_config = defaultStarSeedConfig();
        auto seed_plan = std::make_shared<SeedSearchPlan>(
            SeedSearchPlan{delivery, {}, seed_config, {}});
        initialization_started = Clock::now();
        auto finder = checked(bindSeedBackend(options.mapping_backends.seed, options.genome_dir, index, reference, seed_plan));
        report.seed_bind_seconds = elapsed(initialization_started);
        initialization_started = Clock::now();
        auto builder = checked(bindWindowBackend(options.mapping_backends.window, reference));
        auto stitcher = checked(bindSingleStitchBackend(options.mapping_backends.stitch, reference));
        const auto& storage = reference->storage();
        const auto win_bits = std::min<std::uint32_t>(16, storage.chromosome_bin_bits);
        const WindowConfig window_config{50, win_bits,
            storage.chromosome_bin_bits-win_bits,
            (storage.forward.size()+reference->synthetic().size())/(1ULL<<win_bits)+1,
            9, 4, 50, 10, 10000, 0, 0};
        const auto stitch_config = defaultStarSingleStitchConfig();
        const auto score = defaultStarScoreConfig();
        const CompatibilityLimits limits{650, 1024, 20, 10000, 255};
        const WorkspaceBudget budget{std::numeric_limits<std::uint64_t>::max(), 128};
        const SingleCandidateMappingConfig candidate_config{
            window_config, stitch_config, score, limits};
        const auto* candidate_setting=std::getenv("KRINON_SE_CANDIDATE");
        const std::string_view candidate_mode=candidate_setting?candidate_setting:"legacy";
        if(candidate_mode!="legacy"&&candidate_mode!="full-unique"&&candidate_mode!="anchor-unique"&&candidate_mode!="anchor-pair"&&candidate_mode!="splice-pair")throw std::runtime_error("KRINON_SE_CANDIDATE must be legacy, full-unique, anchor-unique, anchor-pair or splice-pair");
        const auto reuse_mode=candidateReuseModeFromEnvironment();
        const bool enable_unique=candidate_mode=="full-unique"&&!profile&&reuse_mode==CandidateReuseMode::Off;
        const bool enable_splice=candidate_mode=="splice-pair"&&!profile&&reuse_mode==CandidateReuseMode::Off&&resolvedReuseModeFromEnvironment()==ResolvedReuseMode::Off;
        const bool enable_pair=candidate_mode=="anchor-pair"&&!profile&&reuse_mode==CandidateReuseMode::Off;
        const bool enable_anchor=candidate_mode=="anchor-unique"&&!profile&&reuse_mode==CandidateReuseMode::Off;
        auto mapper = checked(enable_splice?makeSplicePairMapper(reference,finder,builder,stitcher,candidate_config,defaultStarSelectionConfig(),true):enable_pair?makeAnchorPairMapper(reference,finder,builder,stitcher,candidate_config,defaultStarSelectionConfig(),true):enable_anchor?makeAnchorUniqueMapper(reference,finder,builder,stitcher,candidate_config,defaultStarSelectionConfig(),true):enable_unique?makeFullUniqueMapper(reference,finder,builder,stitcher,candidate_config,defaultStarSelectionConfig(),true,FullUniqueMode::Normal):composeSingleCandidateMapper(reference, finder,builder, stitcher, candidate_config));
        if(candidate_mode=="full-unique"&&!enable_unique)std::fprintf(stderr,"full_unique requested=full-unique actual=legacy reason=stage_profile_or_reuse\n");
        if(candidate_mode=="anchor-unique"&&!enable_anchor)std::fprintf(stderr,"anchor_unique requested=anchor-unique actual=legacy reason=stage_profile_or_reuse\n");
        if(candidate_mode=="anchor-pair"&&!enable_pair)std::fprintf(stderr,"anchor_pair requested=anchor-pair actual=legacy reason=stage_profile_or_reuse\n");
        if(candidate_mode=="splice-pair"&&!enable_splice)std::fprintf(stderr,"splice_pair requested=splice-pair actual=legacy reason=stage_profile_or_reuse\n");
        mapper = checked(bindCandidateReuse(mapper, *finder, options.mapping_backends.window,
            options.mapping_backends.stitch, profile, reuse_mode));
        auto selector = makeStarAlignmentSelector();
        const auto selection = defaultStarSelectionConfig();
        const auto filter = defaultStarReadFilterConfig();
        auto sam = defaultStarSamConfig();
        sam.unmapped_within = options.outSAMunmappedWithin;
        sam.outSAMorder = options.outSAMorder;
        auto projector = makeStarSingleSamProjector();
        const auto sj_config = defaultStarSjOutputConfig();
        const SinglePipelineConfig pipeline_config{selection, filter, sj_config,
            sam, stitch_config, limits};
        auto pipeline = checked(composeSinglePipeline(reference,
            SingleKernelBundle{mapper, selector, projector}, pipeline_config));
        pipeline = checked(bindResolvedReuse(pipeline,reference,projector,pipeline_config,
            ResolvedReuseConfig{resolvedReuseModeFromEnvironment(),{},{}},
            enable_unique && mapper->backendId()=="full-unique-se-v1" && options.threads<=32));
        pipeline=checked(bindInterleavedSinglePipeline(reference,SingleKernelBundle{mapper,selector,projector},pipeline_config,pipeline,interleave_mode,
            enable_pair&&options.threads<=32&&resolvedReuseModeFromEnvironment()==ResolvedReuseMode::Off));
        BatchComputer batch_compute;
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
        InterleavedBatchAudit diagnostic;diagnostic.aggregate_only=true;
        std::mutex diagnostic_mutex;
        std::uint64_t observer_merge_ns=0;
        if(const auto* batch=dynamic_cast<const IInterleavedSinglePipeline*>(pipeline.get()))
            batch_compute=[pipeline,batch,&diagnostic,&diagnostic_mutex,&observer_merge_ns](ReadBatch& reads,StageWorkspace& workspace,LegacyRandomState& rng,void* context,EffectsConsumer emit,const std::atomic<bool>& cancelled){
                InterleavedBatchAudit a;a.aggregate_only=true;
                auto status=batch->computeBatch(reads,workspace,rng,context,emit,cancelled,&a);
                if(std::holds_alternative<Failure>(status))return status;
                if(!a.successful(reads.fragments.size())||a.completion_order.capacity()!=0)
                    throw std::runtime_error("interleave diagnostic successful-batch invariant");
                const auto before=std::chrono::steady_clock::now();
                std::lock_guard lock(diagnostic_mutex);
                diagnostic.admitted+=a.admitted;
                diagnostic.completed+=a.completed;
                diagnostic.refilled+=a.refilled;
                diagnostic.backpressure_steps+=a.backpressure_steps;
                diagnostic.scalar_fallbacks+=a.scalar_fallbacks;
                diagnostic.management_passes+=a.management_passes;
                diagnostic.batch_ns+=a.batch_ns;
                diagnostic.normal_ns+=a.normal_ns;
                diagnostic.pinned_ns+=a.pinned_ns;
                diagnostic.callback_normal_ns+=a.callback_normal_ns;
                diagnostic.callback_pinned_ns+=a.callback_pinned_ns;
                diagnostic.completion_ns+=a.completion_ns;
                diagnostic.scalar_ns+=a.scalar_ns;
                diagnostic.batch_scopes+=a.batch_scopes;
                diagnostic.progress_scopes+=a.progress_scopes;
                diagnostic.completion_scopes+=a.completion_scopes;
                diagnostic.scalar_scopes+=a.scalar_scopes;
                diagnostic.whole_reads+=a.whole_reads;
                diagnostic.pair_reads+=a.pair_reads;
                diagnostic.regular_reads+=a.regular_reads;
                diagnostic.callback_attempts+=a.callback_attempts;
                diagnostic.emitted+=a.emitted;

                diagnostic.maximum_active=std::max(diagnostic.maximum_active,a.maximum_active);
                diagnostic.maximum_ready=std::max(diagnostic.maximum_ready,a.maximum_ready);
                for(unsigned i=0;i<4;++i)diagnostic.normal_steps[i]+=a.normal_steps[i];
                // Includes lock acquisition and scalar merge; excludes lock release.
                observer_merge_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-before).count();
                return status;
            };
#else
        if(const auto* batch=dynamic_cast<const IInterleavedSinglePipeline*>(pipeline.get()))
            batch_compute=[pipeline,batch](ReadBatch& reads,StageWorkspace& workspace,LegacyRandomState& rng,void* context,EffectsConsumer emit,const std::atomic<bool>& cancelled){return batch->computeBatch(reads,workspace,rng,context,emit,cancelled);};
#endif
        sam.command_line_full = options.command_line;
        sam.command_line_user = sam.command_line_full;
        const BaselineIdentity baseline{"2.7.11b", {}, {}, {}, {}, {}};
        const auto sam_header = checked(encodeSamHeader(
            *reference->view().metadata, sam, baseline));
        report.pipeline_setup_seconds = elapsed(initialization_started);
        if (!profile) {
            InputSpec input_spec{Layout::SE, {}, {}, {}};
            input_spec.groups.push_back(InputGroup{{options.reads_fastq, {}}});
            const auto& input_backend = fastqSourceBackend();
            if (options.io_backend != "pread" && options.io_backend != "mmap" && options.io_backend != "buffered")
                throw std::runtime_error("unknown FASTQ IO backend");
            auto source = checked(input_backend.open(input_spec));
            const auto mapping_started = std::chrono::system_clock::now();
            auto sink = checked(bufferedSamSinkBackend().open(
                OutputFiles{options.output_sam, job_started, mapping_started, options.outFileNamePrefix}));
            const auto coarse_started=Clock::now();
            auto aligned = checked(runParallelAlignment(*source, *sink, sam_header,
                sj_config, *reference->view().metadata, options.threads, 1ULL<<20,
                [pipeline, budget] { return pipeline->createWorkspace(budget); },
                [pipeline](RawFragment&& raw, StageWorkspace& workspace,
                           LegacyRandomState& rng) -> Result<FragmentEffects> {
                    // The local FASTQ source was opened with Layout::SE: it constructs
                    // exactly mate 0 with quality after validating each external record.
                    auto& mate = *raw.mates[0];
                    auto read = prepareSingleFastq(std::move(mate.header), std::move(mate.sequence),
                                        std::move(*mate.quality), raw.id.ordinal);
                    return pipeline->computeSingle(std::move(read), workspace, rng);
                },std::move(batch_compute)));
            if(const auto* reuse=dynamic_cast<const ResolvedReusePipeline*>(pipeline.get()))reuse->writeReport(std::clog);
            report.reads=aligned.fragments; report.records=aligned.sam_records;
            report.mapping_wall_seconds=elapsed(coarse_started);
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
            if(diagnostic.batch_scopes){
                if(diagnostic.emitted!=aligned.fragments)throw std::runtime_error("interleave diagnostic committed read count");
                std::clog<<"interleave_diagnostic scope=worker_serial_elapsed_not_CPU aggregate_only=1";
                std::clog<<" admitted="<<diagnostic.admitted;
                std::clog<<" completed="<<diagnostic.completed;
                std::clog<<" refilled="<<diagnostic.refilled;
                std::clog<<" backpressure_steps="<<diagnostic.backpressure_steps;
                std::clog<<" scalar_fallbacks="<<diagnostic.scalar_fallbacks;
                std::clog<<" management_passes="<<diagnostic.management_passes;
                std::clog<<" batch_ns="<<diagnostic.batch_ns;
                std::clog<<" normal_ns="<<diagnostic.normal_ns;
                std::clog<<" pinned_ns="<<diagnostic.pinned_ns;
                std::clog<<" callback_normal_ns="<<diagnostic.callback_normal_ns;
                std::clog<<" callback_pinned_ns="<<diagnostic.callback_pinned_ns;
                std::clog<<" completion_ns="<<diagnostic.completion_ns;
                std::clog<<" scalar_ns="<<diagnostic.scalar_ns;
                std::clog<<" batch_scopes="<<diagnostic.batch_scopes;
                std::clog<<" progress_scopes="<<diagnostic.progress_scopes;
                std::clog<<" completion_scopes="<<diagnostic.completion_scopes;
                std::clog<<" scalar_scopes="<<diagnostic.scalar_scopes;
                std::clog<<" whole_reads="<<diagnostic.whole_reads;
                std::clog<<" pair_reads="<<diagnostic.pair_reads;
                std::clog<<" regular_reads="<<diagnostic.regular_reads;
                std::clog<<" callback_attempts="<<diagnostic.callback_attempts;
                std::clog<<" emitted="<<diagnostic.emitted;

                std::clog<<" maximum_active="<<diagnostic.maximum_active<<" maximum_ready="<<diagnostic.maximum_ready;
                for(unsigned i=0;i<4;++i)std::clog<<" normal_active"<<(i+1)<<"="<<diagnostic.normal_steps[i];
                std::clog<<" clock_reads="<<(diagnostic.clockReads()+2*diagnostic.batch_scopes)<<" observer_merge_ns="<<observer_merge_ns
                    <<" audit_bytes="<<sizeof(InterleavedBatchAudit)<<" summary_mutex_bytes="<<sizeof(diagnostic_mutex)<<'\n';
            }
#endif
            return report;
        }
        InputSpec input_spec{Layout::SE, {}, {}, {}};
        input_spec.groups.push_back(InputGroup{{options.reads_fastq, {}}});
        if (options.io_backend != "pread" && options.io_backend != "mmap" && options.io_backend != "buffered")
            throw std::runtime_error("unknown FASTQ IO backend");
        const auto& input_backend = fastqSourceBackend();
        auto source = checked(input_backend.open(input_spec));
        const auto mapping_started = std::chrono::system_clock::now();
        auto sink = checked(bufferedSamSinkBackend().open(
            OutputFiles{options.output_sam, job_started, mapping_started, options.outFileNamePrefix}));
        const auto mapping_wall_started = Clock::now();
        checked(sink->begin(sam_header));
        const bool concurrent_output = sink->concurrentWrites();
        checked(source->prepareParallel(1ULL << 20, options.threads));
        const bool concurrent_input = source->concurrentReads();
        std::vector<WorkerAlignmentReduction> reductions(options.threads);
        // Each worker owns its workspaces, RNG and reductions. Completed
        // batches submit immediately; only non-concurrent sinks need a lock.
        std::vector<WorkerTiming> timings(options.threads);
        std::mutex input_mutex, output_mutex, failure_mutex;
        std::atomic<bool> stopped{false};
        std::string error;
        const auto fail = [&](const std::exception& failure) {
            {
                std::lock_guard lock(failure_mutex);
                if (error.empty())
                    error = failure.what();
                stopped.store(true);
                if (concurrent_input) source->cancel();
            }
        };
        std::vector<std::jthread> workers;
        try {
            workers.reserve(options.threads);
            for (std::uint32_t worker = 0; worker < options.threads; ++worker) {
                workers.emplace_back([&, worker] {
                    try {
                        auto seed_workspace = checked(finder->createWorkspace(limits, budget));
                        auto window_workspace = checked(builder->createWorkspace(
                            window_config, reference->view(), limits, budget));
                        auto stitch_workspace = checked(stitcher->createWorkspace(
                            stitch_config, score, reference->view(), limits, budget));
                        auto sam_workspace =
                            checked(projector->createWorkspace(sam, limits, budget));
                        LegacyRandomState random{};
                        random.engine.seed(777);
                        auto& timing = timings[worker].values;
                        SeedBatch seeds{};
                        WindowBatch windows{};
                        while (!stopped.load()) {
                            std::optional<ReadBatch> task;
                            if (concurrent_input) {
                                const auto reading = Clock::now();
                                task = checked(source->next(1ULL << 20));
                                timing.input_read_seconds += elapsed(reading);
                            } else {
                                const auto waiting = Clock::now();
                                std::lock_guard lock(input_mutex);
                                timing.input_wait_seconds += elapsed(waiting);
                                if (stopped.load())
                                    break;
                                const auto reading = Clock::now();
                                task = checked(source->next(1ULL << 20));
                                timing.input_read_seconds += elapsed(reading);
                            }
                            if (!task)
                                break;
                            const auto previous_records = timing.records;
                            OutputBatch output{task->id, {}};
                            std::vector<FragmentJunctions> batch_junctions;
                            std::vector<StatsDelta> batch_statistics;
                            output.fragments.reserve(task->fragments.size());
                            batch_junctions.reserve(task->fragments.size());
                            batch_statistics.reserve(task->fragments.size());
                            for (auto& raw : task->fragments) {
                                if (stopped.load()) return;
                                // Bound SE FASTQ source constructs mate 0 and its quality.
                                auto& mate = *raw.mates[0];
                                const auto preparing = Clock::now();
                                auto read = prepareSingleFastq(std::move(mate.header), std::move(mate.sequence),
                                                    std::move(*mate.quality), raw.id.ordinal);
                                timing.prepare_seconds += elapsed(preparing);
                                CandidateSet candidates{};
                                auto started = Clock::now();
                                checked(finder->find(read.mapping.view(), *seed_workspace, seeds));
                                timing.seed_seconds += elapsed(started);
                                if (seeds.markers.normal_early_stop) {
                                    candidates.generation = reference->view().generation;
                                    candidates.markers = seeds.markers;
                                } else {
                                    started = Clock::now();
                                    checked(builder->build(read.mapping.view(), seeds, reference->view(),
                                        window_config, *window_workspace, windows));
                                    timing.window_seconds += elapsed(started);
                                    if (windows.markers.normal_early_stop) {
                                        candidates.generation = windows.generation;
                                        candidates.markers = windows.markers;
                                    } else {
                                        started = Clock::now();
                                        checked(stitcher->stitchSingle(read.mapping, windows,
                                            reference->view(), stitch_config, score, *stitch_workspace, candidates));
                                        timing.stitch_seconds += elapsed(started);
                                    }
                                }
                                SelectionResult selected{};
                                started = Clock::now();
                                checked(selector->select(read.mapping.view(), candidates, selection, random, selected));
                                const auto decision = checked(filterRead(read.mapping.view(), candidates, selected, filter));
                                batch_junctions.push_back(checked(collectJunctions(read.mapping.view(),
                                    candidates, selected, decision, sj_config)));
                                timing.selection_seconds += elapsed(started);
                                started = Clock::now();
                                auto projected = checked(projector->projectSingle(read, candidates, selected,
                                    decision, reference->view(), sam, selection, stitch_config, *sam_workspace));
                                batch_statistics.push_back(checked(deriveStatistics(read.mapping.view(),
                                    candidates, selected, decision, projected.disposition)));
                                output.fragments.push_back(checked(encodeSam(read.original.id, projected)));
                                ++timing.reads;
                                timing.records += projected.records.size();
                                timing.sam_seconds += elapsed(started);
                            }
                            const auto writing = Clock::now();
                            if (concurrent_output) {
                                checked(sink->submit(std::move(output)));
                            } else {
                                const auto waiting = Clock::now();
                                std::unique_lock lock(output_mutex);
                                timing.commit_wait_seconds += elapsed(waiting);
                                checked(sink->submit(std::move(output)));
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
            source->cancel();
            sink->cancel();
            throw std::runtime_error(error);
        }
        auto finished = finishConcurrentAlignment(reductions, *sink, sj_config, *reference->view().metadata);
        if (std::holds_alternative<Failure>(finished)) { source->cancel(); sink->cancel(); }
        checked(std::move(finished));
        report.mapping_wall_seconds = elapsed(mapping_wall_started);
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
        return report;
    } catch (const std::exception& error) {
        return Failure{ErrorKind::Internal, Stage::Finish, {}, 1, error.what()};
    }
}

} // namespace krinon::star2711b
