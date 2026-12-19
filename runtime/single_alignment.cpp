#include "defaults.hpp"
#include "reporting_reference.hpp"
#include "variant_mapping.hpp"
#include "../chimeric/detector.hpp"
#include "../reads/fastq_prepare.hpp"
#include "../splice_junction/table_writer.hpp"
#include "single_alignment.hpp"
#include "../seed_search/star_search.hpp"
#include "../window/star_window.hpp"
#include "../stitching/single_stitch.hpp"
#include "../pipeline/single_end/mapping_interface.hpp"
#include "../pipeline/single_end/anchor_pair.hpp"
#include <cstdlib>
#include <cstdio>
#include "../selection/star_select.hpp"
#include "../sam/star_single.hpp"
#include "../pipeline/single_end/pipeline.hpp"
#include "../output/sink.hpp"
#include "quant_sink.hpp"
#include "sam_sink.hpp"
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

Result<SingleSamReport> runSingleSam(const SingleSamOptions& request_options) {
    try {
        auto options=request_options;
        if (options.junctions.two_pass) return runTwoPass(options, runSingleSam);
        options.align.startJunctionFilter();
        const bool insert=options.junctions.insert();
        // The saved Krinon extension encodes the old ranks. Use the built-in
        // exact suffix search on updated ranks, retaining the other backends.
        if (insert) options.mapping_backends.seed="star";

        if (options.threads == 0 || options.threads > 256)
            throw std::runtime_error("invalid worker count");
        if (options.outSAMorder != "Paired" && options.outSAMorder != "PairedKeepInputOrder")
            throw std::runtime_error("unknown SAM order");
        auto output_options = options.output;
        output_options.keep_input_order = options.outSAMorder == "PairedKeepInputOrder";
        checked(requireAvailableStitchBackend(options.mapping_backends.stitch));
        const auto job_started = std::chrono::system_clock::now();
        const bool krinon = options.mapping_backends.allKrinon();
        const bool profile = options.profile_stages;
        if (profile && options.align.chim.minimum)
            throw std::invalid_argument("stage profiling does not support chimeric output");
        if (profile && !options.attributes.vcf.empty())
            throw std::invalid_argument("stage profiling does not support variant output");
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
        options.reads.limits.suffix_limit=static_cast<const SuffixArrayIndex&>(*index).suffixLengthMax();
        options.attributes.first_added=reference->storage().metadata.chromosomes.size();
        if (insert) insertRuntimeJunctions(options.junctions,
            options.outFileNamePrefix.value_or(options.output_sam.string()+".")+"_STARgenome/",
            options.threads,reference,index);
        report.index_load_seconds = elapsed(initialization_started);
        const SeedDeliveryContract delivery{SeedContract::Star2711bEquivalent,
            HitOrder::Star2711b, true, true, true, 1,
            std::string(star_seed_search_domain)};
        auto seed_config = options.align.seeds;
        seed_config.ordered_multihits = options.align.chim.minimum!=0;
        auto seed_plan = std::make_shared<SeedSearchPlan>(
            SeedSearchPlan{delivery, {}, seed_config, {}});
        initialization_started = Clock::now();
        auto finder = checked(bindSeedBackend(options.mapping_backends.seed, options.genome_dir, index, reference, seed_plan));
        report.seed_bind_seconds = elapsed(initialization_started);
        initialization_started = Clock::now();
        auto builder = checked(bindWindowBackend(options.mapping_backends.window, reference));
        auto stitcher = checked(bindSingleStitchBackend(options.mapping_backends.stitch, reference));
        const auto& storage = reference->storage();
        std::unique_ptr<chimeric::Detector> chim;
        if (auto settings=options.align.chim;settings.minimum) {
            settings.outer_template=output_options.outer_template;
            settings.solo=options.quant.solo.enabled;
            settings.intron_max=options.align.stitch.common.alignIntronMax;
            settings.mate_gap_max=options.align.stitch.alignMatesGapMax;
            chim=std::make_unique<chimeric::Detector>(settings,options.align.score,storage.forward,storage.metadata,
                options.outFileNamePrefix.value_or(options.output_sam.string()+"."),options.attributes.group_ids);
        }
        const auto window_config=options.align.window(storage.chromosome_bin_bits,
            storage.forward.size()+reference->synthetic().size());
        auto stitch_config = options.align.single();
        stitch_config.common.chimeric=bool(chim);
        if (options.attributes.strand) stitch_config.common.outSAMstrandField="intronMotif";
        const auto score = options.align.score;
        const CompatibilityLimits limits{650, 1024, 20, 10000, 255};
        const WorkspaceBudget budget{std::numeric_limits<std::uint64_t>::max(), 128};
        const SingleCandidateMappingConfig candidate_config{
            window_config, stitch_config, score, limits};
        auto mapper = checked(composeSingleCandidateMapper(reference, finder,
            builder, stitcher, candidate_config));
        auto selector = makeStarAlignmentSelector();
        const auto selection = options.align.selection;
        const auto* requested = std::getenv("KRINON_SE_CANDIDATE");
        const std::string_view candidate_mode = requested ? requested :
            (krinon ? "anchor-pair" : "legacy");
        if (candidate_mode != "legacy" && candidate_mode != "full-unique" && candidate_mode != "anchor-pair")
            throw std::runtime_error("KRINON_SE_CANDIDATE must be legacy, full-unique or anchor-pair");
        if (candidate_mode == "full-unique") {
            std::fprintf(stderr, "candidate requested=full-unique actual=legacy reason=withdrawn_unproven_best_score\n");
        } else if (candidate_mode == "anchor-pair") {
            if (!profile && options.threads <= 32)
                mapper = checked(makeAnchorPairMapper(reference, finder, builder, stitcher,
                    candidate_config, selection, true));
            else std::fprintf(stderr, "candidate requested=anchor-pair actual=legacy reason=profile_or_threads\n");
        }
        const auto filter = options.align.filter;
        const FastqPreparation preparation{filter.outFilterMismatchNmax,
            filter.outFilterMismatchNoverReadLmax,options.reads.clipping.get()};
        auto sam = defaultStarSamConfig();
        sam.unmapped_within = options.outSAMunmappedWithin;
        sam.outSAMorder = options.outSAMorder;
        sam.enabled = output_options.enabled() || options.quant.enabled() || options.attributes.fastx;
        auto projector = makeStarSingleSamProjector();
        const auto sj_config = options.align.sj;
        SinglePipelineConfig pipeline_config{selection, filter, sj_config,
            sam, stitch_config, limits};
        pipeline_config.chim=chim.get();
        ReportingReference reporting(*reference,options.genome_dir,options.align.original,
                                     options.align.stitch.common.alignIntronMin);
        pipeline_config.coordinates=reporting.coordinates();
        const auto* reuse = std::getenv("KRINON_SE_MEMO");
        const bool memoize = !sj_config.novel && selection.outMultimapperOrder=="Old_2.4" && krinon && !profile && (!reuse || std::string_view(reuse) == "1");
        const auto compose = memoize ? composeMemoizedFastqPipeline : composeSinglePipeline;
        if (memoize) std::fprintf(stderr, "KRINON_SE_MEMO enabled=1 payload_mib=2048\n");
        auto pipeline = checked(compose(reference,
            SingleKernelBundle{mapper, selector, projector}, pipeline_config));
        std::shared_ptr<const ISingleReadPipeline> remap;
        if (chim && options.attributes.wasp) {
            auto ordinary=pipeline_config;
            ordinary.chim=nullptr;
            remap=checked(composeSinglePipeline(reference,
                SingleKernelBundle{mapper,selector,projector},ordinary));
        }
        options.attributes.header(sam);
        sam.command_line_full = options.command_line;
        sam.command_line_user = sam.command_line_full;
        const BaselineIdentity baseline{"2.7.11b", {}, {}, {}, {}, {}};
        const auto sam_header = checked(encodeSamHeader(
            *reporting.view().metadata, sam, baseline));
        if (chim) chim->openRecords(reference->view(),options.attributes,defaultStarSamConfig(),
            options.outFileNamePrefix.value_or(options.output_sam.string()+"."),sam_header);
        report.pipeline_setup_seconds = elapsed(initialization_started);
        if (!profile) {
            InputSpec input_spec{Layout::SE, {}, {}, {}};
            input_spec.groups.push_back(InputGroup{{options.reads_fastq, {}}});
            input_spec.readMapNumber = options.read_limit;
            for (const auto& group : options.more_inputs) input_spec.groups.push_back(InputGroup{group});
            const auto& input_backend = fastqSourceBackend();
            if (options.io_backend != "pread" && options.io_backend != "mmap" && options.io_backend != "buffered")
                throw std::runtime_error("unknown FASTQ IO backend");
            input_spec.separators=options.attributes.separators;
            input_spec.readFilesCommand=options.reads.command;
            input_spec.quality_shift=options.reads.quality_shift;
            input_spec.capture_originals=options.attributes.fastx;
            addBarcodeInputs(input_spec,options.quant.solo,options.reads);
            auto source = checked(input_backend.open(input_spec));
            const auto mapping_started = std::chrono::system_clock::now();
            auto sink = checked(openAlignmentSink(
                OutputFiles{options.output_sam, job_started, mapping_started, options.outFileNamePrefix, sj_config.enabled},
                output_options, *reporting.view().metadata, options.threads));
            addSamOptions(sink,options.attributes,reporting.view(),
                options.outFileNamePrefix.value_or(options.output_sam.string()+"."),1);
            addQuantification(sink, options, reporting.view());
            const auto coarse_started=Clock::now();
            // Release the index with the last worker, before the coordinate sorter starts.
            mapper.reset(); finder.reset(); index.reset();
            WorkspaceFactory workspace = [pipeline, budget] { return pipeline->createWorkspace(budget); };
            const auto build=[preparation](std::shared_ptr<const ISingleReadPipeline> pipeline) {
                return [pipeline,preparation](RawFragment&& raw, StageWorkspace& workspace,
                           LegacyRandomState& rng) -> Result<FragmentEffects> {
                    // The local FASTQ source was opened with Layout::SE: it constructs
                    // exactly mate 0 with quality after validating each external record.
                    auto& mate = *raw.mates[0];
                    auto read = prepareSingleFastq(std::move(mate.header), std::move(mate.sequence),
                                        std::move(*mate.quality), raw.id.ordinal, preparation);
                    read.original.id=raw.id;
                    return pipeline->computeSingle(std::move(read), workspace, rng);
                };
            };
            WorkspaceFactory retry_workspace;
            FragmentComputer retry;
            if (remap) {
                retry_workspace=[remap,budget]{return remap->createWorkspace(budget);};
                retry=build(std::move(remap));
            }
            auto compute=withVariants(options.attributes,*reference->view().metadata,workspace,
                build(std::move(pipeline)),std::move(retry_workspace),std::move(retry));
            auto aligned = checked(runParallelAlignment(*source, *sink, sam_header,
                sj_config, *reporting.view().metadata, options.threads, 1ULL<<20,
                std::move(workspace),std::move(compute),options.align.random_seed));
            if (chim) chim->finish(options.command_line);
            report.reads=aligned.fragments; report.records=aligned.sam_records;
            report.mapping_wall_seconds=elapsed(coarse_started);
            return report;
        }
        InputSpec input_spec{Layout::SE, {}, {}, {}};
        input_spec.groups.push_back(InputGroup{{options.reads_fastq, {}}});
        input_spec.readMapNumber = options.read_limit;
        for (const auto& group : options.more_inputs) input_spec.groups.push_back(InputGroup{group});
        if (options.io_backend != "pread" && options.io_backend != "mmap" && options.io_backend != "buffered")
            throw std::runtime_error("unknown FASTQ IO backend");
        const auto& input_backend = fastqSourceBackend();
        input_spec.separators=options.attributes.separators;
        input_spec.readFilesCommand=options.reads.command;
        input_spec.quality_shift=options.reads.quality_shift;
        input_spec.capture_originals=options.attributes.fastx;
        addBarcodeInputs(input_spec,options.quant.solo,options.reads);
        auto source = checked(input_backend.open(input_spec));
        const auto mapping_started = std::chrono::system_clock::now();
        auto sink = checked(openAlignmentSink(
            OutputFiles{options.output_sam, job_started, mapping_started, options.outFileNamePrefix, sj_config.enabled},
            output_options, *reporting.view().metadata, options.threads));
        addSamOptions(sink,options.attributes,reporting.view(),
            options.outFileNamePrefix.value_or(options.output_sam.string()+"."),1);
        addQuantification(sink, options, reporting.view());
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
                sink->stopWaiting();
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
                        random.engine.seed(options.align.random_seed*(worker+1));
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
                            output.barcodes = std::move(task->barcodes);
                            output.worker=worker;
                            if (!task->fragments.empty()) output.file_group=task->fragments.front().id.file_group;
                            output.originals=std::move(task->originals);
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
                                                    std::move(*mate.quality), raw.id.ordinal, preparation);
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
                                checked(sink->append(output, read.original.id, projected));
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
        pipeline.reset(); mapper.reset(); finder.reset(); index.reset();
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
