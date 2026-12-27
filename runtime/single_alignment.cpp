#include "single_alignment.hpp"
#include "alignment_setup.hpp"
#include "reporting_reference.hpp"
#include "../reads/fastq_prepare.hpp"
#include "../selection/star_select.hpp"
#include "../index/junction_search.hpp"
#include "../seed_search/krinon_search.hpp"
#include "single_profile.hpp"
#include "../pipeline/single_end/anchor_pair.hpp"
#include "../sam/star_single.hpp"
#include <cstdio>

#include <chrono>
#include <cstdlib>
#include <utility>

namespace krinon::star2711b {
using namespace alignment;
namespace {
FragmentComputer singleComputer(std::shared_ptr<const ISingleReadPipeline> pipeline,
                                FastqPreparation preparation) {
    return
        [pipeline = std::move(pipeline), preparation](RawFragment&& raw, StageWorkspace& workspace,
                                                      LegacyRandomState& rng) -> Result<FragmentEffects> {
            // Single-end adapters supply mate 0 with quality values, including synthetic FASTA
            // quality.
            auto& mate = *raw.mates[0];
            auto read = prepareSingleFastq(std::move(mate.header), std::move(mate.sequence),
                                           std::move(*mate.quality), raw.id.ordinal, preparation);
            read.original.id = raw.id;
            return pipeline->computeSingle(std::move(read), workspace, rng);
        };
}

bool useAnchorPairs(bool krinon, bool profile, unsigned threads) {
    const auto* requested = std::getenv("KRINON_SE_CANDIDATE");
    const std::string_view candidate_mode = requested ? requested : (krinon ? "anchor-pair" : "legacy");
    if (candidate_mode != "legacy" && candidate_mode != "full-unique" && candidate_mode != "anchor-pair")
        throw std::runtime_error("KRINON_SE_CANDIDATE must be legacy, full-unique or anchor-pair");
    if (candidate_mode == "full-unique") {
        std::fprintf(
            stderr, "candidate requested=full-unique actual=legacy reason=withdrawn_unproven_best_score\n");
    } else if (candidate_mode == "anchor-pair") {
        if (!profile && threads <= 32) return true;
        std::fprintf(stderr, "candidate requested=anchor-pair actual=legacy reason=profile_or_threads\n");
    }
    return false;
}

} // namespace

Result<SingleSamReport> runSingleSam(const SingleSamOptions& request_options) {
    try {
        auto options = request_options;
        if (options.junctions.two_pass) return runTwoPass(options, runSingleSam);
        options.align.startJunctionFilter();
        const bool insert = options.junctions.insert();

        if (options.threads == 0 || options.threads > 256) throw std::runtime_error("invalid worker count");
        if (options.outSAMorder != "Paired" && options.outSAMorder != "PairedKeepInputOrder")
            throw std::runtime_error("unknown SAM order");
        options.output.keep_input_order = options.outSAMorder == "PairedKeepInputOrder";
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
            return std::chrono::duration<double>(Clock::now() - start).count();
        };
        SingleSamReport report{};
        auto initialization_started = Clock::now();
        auto reference = checked(loadGenomeReference(options.genome_dir));
        report.reference_load_seconds = elapsed(initialization_started);
        SuffixArrayIndexBackend backend({}, insert || options.mapping_backends.seed != "krinon");
        SearchIndexRequest request{"krinon-sa", options.genome_dir / "index.sa", {}};
        initialization_started = Clock::now();
        auto index = checked(backend.load(request, reference));
        options.reads.limits.suffix_limit = static_cast<const SuffixArrayIndex&>(*index).suffixLengthMax();
        options.attributes.first_added = reference->storage().metadata.chromosomes.size();
        bool updated = false;
        if (insert) {
            const auto generation = index->identity().generation;
            insertRuntimeJunctions(options.junctions, outputPrefix(options) + "_STARgenome/",
                                   options.threads, reference, index);
            // The saved search tables still match if all junctions were already indexed.
            updated = index->identity().generation.value != generation.value;
        }
        report.index_load_seconds = elapsed(initialization_started);
        auto seed_plan = makeSeedPlan(options.align.seeds, updated || options.align.chim.minimum != 0);
        initialization_started = Clock::now();
        auto finder = checked(
            updated && options.mapping_backends.seed == "krinon"
                ? makeKrinonSeedFinder(JunctionSearchTables::build(index, reference, options.threads),
                                       seed_plan)
                : bindSeedBackend(options.mapping_backends.seed, options.genome_dir, index, reference,
                                  seed_plan, true));
        report.seed_bind_seconds = elapsed(initialization_started);
        initialization_started = Clock::now();
        auto builder = checked(bindWindowBackend(options.mapping_backends.window, reference));
        auto stitcher = checked(bindSingleStitchBackend(options.mapping_backends.stitch, reference));
        const auto& storage = reference->storage();
        auto chim = makeDetector(options, *reference);
        const auto window_config = options.align.window(
            storage.chromosome_bin_bits, storage.forward.size() + reference->synthetic().size());
        auto stitch_config = options.align.single();
        stitch_config.common.chimeric = bool(chim);
        if (options.attributes.strand) stitch_config.common.outSAMstrandField = "intronMotif";
        const auto score = options.align.score;
        const SingleCandidateMappingConfig candidate_config{window_config, stitch_config, score, limits};
        const auto& selection = options.align.selection;
        const bool anchors = useAnchorPairs(krinon, profile, options.threads);
        auto mapper = checked(
            anchors ? makeAnchorPairMapper(reference, finder, builder, stitcher, candidate_config,
                                           selection, true)
                    : composeSingleCandidateMapper(reference, finder, builder, stitcher, candidate_config));
        auto selector = makeStarAlignmentSelector();
        const auto filter = options.align.filter;
        const FastqPreparation preparation{filter.outFilterMismatchNmax,
                                           filter.outFilterMismatchNoverReadLmax,
                                           options.reads.clipping.get()};
        auto sam = projectionConfig(options);
        auto projector = makeStarSingleSamProjector();
        const auto sj_config = options.align.sj;
        SinglePipelineConfig pipeline_config{selection, filter, sj_config, sam, stitch_config, limits};
        pipeline_config.chim = chim.get();
        ReportingReference reporting(*reference, options.genome_dir, options.align.original,
                                     options.align.stitch.common.alignIntronMin);
        pipeline_config.coordinates = reporting.coordinates();
        const auto* reuse = std::getenv("KRINON_SE_MEMO");
        // Chimeric search needs candidates and window order omitted by the selection cache.
        const bool memoize = !chim && !sj_config.novel && krinon && !profile &&
                             selection.outMultimapperOrder == "Old_2.4" &&
                             (!reuse || std::string_view(reuse) == "1");
        const auto compose = memoize ? composeMemoizedFastqPipeline : composeSinglePipeline;
        if (memoize) std::fprintf(stderr, "KRINON_SE_MEMO enabled=1 payload_mib=2048\n");
        auto pipeline =
            checked(compose(reference, SingleKernelBundle{mapper, selector, projector}, pipeline_config));
        std::shared_ptr<const ISingleReadPipeline> remap;
        if (chim && options.attributes.wasp) {
            auto ordinary = pipeline_config;
            ordinary.chim = nullptr;
            remap = checked(composeSinglePipeline(
                reference, SingleKernelBundle{mapper, selector, projector}, ordinary));
        }
        const auto sam_header =
            openSamHeader(options, sam, reference->view(), reporting.view(), chim.get());
        report.pipeline_setup_seconds = elapsed(initialization_started);
        auto io = openAlignmentIO(options, Layout::SE, InputGroup{{options.reads_fastq, {}}},
                                  reporting.view(), job_started);
        const auto mapping_started = Clock::now();
        mapper.reset();
        index.reset();
        if (profile) {
            pipeline.reset();
            auto reductions =
                SingleStageProfile{*finder,    *builder,          *stitcher,        *selector,
                                   *projector, reference->view(), candidate_config, pipeline_config,
                                   sam,        preparation}
                    .run(*io.source, *io.sink, sam_header, options.threads, options.align.random_seed,
                         report);
            finder.reset();
            auto finished =
                finishConcurrentAlignment(reductions, *io.sink, sj_config, *reference->view().metadata);
            if (std::holds_alternative<Failure>(finished)) {
                io.source->cancel();
                io.sink->cancel();
            }
            checked(std::move(finished));
        } else {
            finder.reset();
            const auto aligned = runWorkers(io, sam_header, options, preparation,
                                            *reference->view().metadata, *reporting.view().metadata,
                                            std::move(pipeline), std::move(remap), singleComputer);
            if (chim) chim->finish(options.command_line);
            report.reads = aligned.fragments;
            report.records = aligned.sam_records;
        }
        report.mapping_wall_seconds = elapsed(mapping_started);
        return report;
    } catch (const std::exception& error) {
        return Failure{ErrorKind::Internal, Stage::Finish, {}, 1, error.what()};
    }
}

} // namespace krinon::star2711b
