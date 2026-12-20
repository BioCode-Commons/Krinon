#include "defaults.hpp"
#include "reporting_reference.hpp"
#include "variant_mapping.hpp"
#include "../chimeric/detector.hpp"
#include "../reads/fastq_prepare.hpp"
#include "paired_alignment.hpp"
#include "../seed_search/star_search.hpp"
#include "../seed_search/krinon_search.hpp"
#include "../index/junction_search.hpp"
#include "../window/star_window.hpp"
#include "../stitching/paired_stitch.hpp"
#include "../stitching/krinon_stitch.hpp"
#include "../pipeline/paired_end/mapping_interface.hpp"
#include "../selection/star_select.hpp"
#include "../sam/star_paired.hpp"
#include "../pipeline/paired_end/pipeline.hpp"
#include "../output/sink.hpp"
#include "quant_sink.hpp"
#include "sam_sink.hpp"
#include "../splice_junction/star_junction.hpp"
#include "../statistics/interface.hpp"
#include "alignment_scheduler.hpp"

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
#include <chrono>
#include <utility>

namespace krinon::star2711b {
namespace {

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

Result<PairedSamReport> runPairedSam(const PairedSamOptions& request_options) {
    const auto initialization_started=std::chrono::steady_clock::now();
    try {
        auto options=request_options;
        if (options.junctions.two_pass) return runTwoPass(options, runPairedSam);
        options.align.startJunctionFilter();
        const bool insert=options.junctions.insert();
        // A persistent search extension cannot be reused after a rank change.
#ifdef KRINON_KEEP_STAR_INSERT_SEARCH
        if (insert) options.mapping_backends.seed="star";
#endif

        if (options.outSAMorder != "Paired" && options.outSAMorder != "PairedKeepInputOrder")
            throw std::runtime_error("unknown SAM order");
        auto output_options = options.output;
        output_options.keep_input_order = options.outSAMorder == "PairedKeepInputOrder";
        if (!options.threads || options.threads > 256)
            throw std::runtime_error("invalid worker count");
        checked(requireAvailableStitchBackend(options.mapping_backends.stitch));
        const auto job_started = std::chrono::system_clock::now();
        auto reference=checked(loadGenomeReference(options.genome_dir));
        const bool merge = options.overlap.peOverlapNbasesMin != 0;
        if (merge && options.align.chim.minimum && !options.align.chim.multiple &&
            (options.align.chim.junctions || options.align.chim.separate))
            throw std::invalid_argument("merged reads require --chimMultimapNmax > 0 for Junctions");
        SuffixArrayIndexBackend backend({}, insert || merge || options.mapping_backends.seed != "krinon");
        SearchIndexRequest request{"krinon-sa",options.genome_dir/"index.sa",{}};
        auto index = checked(backend.load(request, reference));
        options.reads.limits.suffix_limit=static_cast<const SuffixArrayIndex&>(*index).suffixLengthMax();
        options.reads.limits.min_overlap=options.overlap.peOverlapNbasesMin;
        options.attributes.first_added=reference->storage().metadata.chromosomes.size();
        if (insert) insertRuntimeJunctions(options.junctions,
            options.outFileNamePrefix.value_or(options.output_sam.string()+".")+"_STARgenome/",
            options.threads,reference,index);
        const SeedDeliveryContract delivery{SeedContract::Star2711bEquivalent,
            HitOrder::Star2711b, true, true, true, 1,
            std::string(star_seed_search_domain)};
        auto seed_config = options.align.seeds;
        seed_config.ordered_multihits = insert || options.align.chim.minimum;
        auto seed_plan = std::make_shared<SeedSearchPlan>(
            SeedSearchPlan{delivery, {}, seed_config, {}});
        auto finder = checked(insert && options.mapping_backends.seed=="krinon" ?
            makeKrinonSeedFinder(JunctionSearchTables::build(index,reference,options.threads),seed_plan) :
            bindSeedBackend(options.mapping_backends.seed, options.genome_dir, index, reference, seed_plan));
        auto builder = checked(bindWindowBackend(options.mapping_backends.window, reference));
        auto stitcher = checked(bindPairedStitchBackend(options.mapping_backends.stitch, reference));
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
        auto stitch_config = options.align.stitch;
        stitch_config.common.chimeric=bool(chim);
        // Merging or projection can change the score seen by the detector.
        if (chim && options.align.chim.multiple && !merge && !options.align.original &&
            options.mapping_backends.stitch == "krinon")
            stitch_config.common.chimeric_min_drop = static_cast<int>(options.align.chim.nonchim_drop);
        if (options.attributes.strand) stitch_config.common.outSAMstrandField="intronMotif";
        // The SAM pipeline consumes only the final selection and its best score.
        stitch_config.selected_alignments_only = !chim && options.mapping_backends.stitch == "krinon";
        const auto score = options.align.score;
        const CompatibilityLimits limits{650, 1024, 20, 10000, 255};
        const WorkspaceBudget budget{std::numeric_limits<std::uint64_t>::max(), 128};
        const PairedCandidateMappingConfig candidate_config{
            window_config, stitch_config, score, limits};
        auto mapper = checked(composePairedCandidateMapper(reference, finder,
            builder, stitcher, candidate_config));
        std::shared_ptr<const ISingleCandidateMapper> merged_mapper;
        std::shared_ptr<const IPairedOverlapRefiner> overlap;
        if (merge) {
            // Keep the STAR prefix table for long, ambiguous or over-limit
            // merged reads. Both finders use the same suffix array.
            auto single_finder = options.mapping_backends.seed == "star" ? finder :
                checked(bindSeedBackend("star", options.genome_dir, index, reference, seed_plan));
#ifndef KRINON_KEEP_STAR_MERGED_SEARCH
            if (options.mapping_backends.seed == "krinon")
                single_finder = makeMergedSeedFinder(finder, single_finder);
#endif
            // A weak single-read window can become the best pair after rescoring
            // both copies of the overlap. Keep STAR's window retention here.
            auto merged_config=options.align.single();
            merged_config.common.chimeric=bool(chim);
            if (options.attributes.strand) merged_config.common.outSAMstrandField="intronMotif";
            auto single_stitch = checked(
#ifndef KRINON_KEEP_STAR_MERGED_STITCH
                options.mapping_backends.stitch == "krinon" ? makeKrinonMergedStitcher(reference) :
#endif
                bindSingleStitchBackend("star", reference));
            merged_mapper = checked(composeSingleCandidateMapper(reference, single_finder,
                builder, single_stitch, {window_config, merged_config,
                                         score, limits}));
            overlap = checked(makeStarPairedOverlapRefiner(reference));
        }
        auto selector = makeStarAlignmentSelector();
        const auto selection = options.align.selection;
        const auto filter = options.align.filter;
        const FastqPreparation preparation{filter.outFilterMismatchNmax,
            filter.outFilterMismatchNoverReadLmax,options.reads.clipping.get()};
        auto sam = defaultStarSamConfig();
        sam.unmapped_within = options.outSAMunmappedWithin;
        sam.outSAMorder = options.outSAMorder;
        sam.enabled = output_options.enabled() || options.quant.enabled() || options.attributes.fastx;
        PairedSamConfig paired_sam{sam, false, output_options.bam_sorted || output_options.bam_unsorted,
                                  output_options.outer_template};
        auto projector = makeStarPairedSamProjector();
        const auto sj_config = options.align.sj;
        PairedPipelineConfig pipeline_config{selection, filter, sj_config,
            paired_sam, stitch_config, options.overlap, score, limits};
        pipeline_config.chim=chim.get();
        ReportingReference reporting(*reference,options.genome_dir,options.align.original,
                                     options.align.stitch.common.alignIntronMin);
        pipeline_config.coordinates=reporting.coordinates();
        const auto* reuse = std::getenv("KRINON_PE_MEMO");
        const bool memoize = !(merge && chim) && selection.outMultimapperOrder=="Old_2.4" && options.mapping_backends.allKrinon() &&
            (!reuse || std::string_view(reuse) == "1");
        const auto compose = memoize ? composeMemoizedPairedFastqPipeline : composePairedPipeline;
        auto pipeline = checked(compose(reference,
            PairedKernelBundle{mapper, merged_mapper, overlap, selector, projector},
            pipeline_config));
        std::shared_ptr<const IPairedReadPipeline> remap;
        if (options.attributes.wasp && (merge || chim)) {
            auto ordinary=pipeline_config;
            ordinary.overlap.peOverlapNbasesMin=0;
            ordinary.chim=nullptr;
            remap=checked(composePairedPipeline(reference,
                PairedKernelBundle{mapper,{},{},selector,projector},ordinary));
        }
        options.attributes.header(sam);
        sam.command_line_full = options.command_line;
        sam.command_line_user = sam.command_line_full;
        const BaselineIdentity baseline{"2.7.11b", {}, {}, {}, {}, {}};
        const auto sam_header = checked(encodeSamHeader(
            *reporting.view().metadata, sam, baseline));
        if (chim) chim->openRecords(reference->view(),options.attributes,defaultStarSamConfig(),
            options.outFileNamePrefix.value_or(options.output_sam.string()+"."),sam_header);
        InputSpec input_spec{Layout::PE, {}, {}, {}};
        input_spec.groups.push_back(InputGroup{{options.mate1_fastq, options.mate2_fastq}});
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
            options.outFileNamePrefix.value_or(options.output_sam.string()+"."),2);
        addQuantification(sink, options, reporting.view());
        const auto coarse_started=std::chrono::steady_clock::now();
        // Release the index with the last worker, before the coordinate sorter starts.
        mapper.reset(); finder.reset(); index.reset(); merged_mapper.reset();
        WorkspaceFactory workspace = [pipeline, budget] { return pipeline->createWorkspace(budget); };
        const auto build=[preparation](std::shared_ptr<const IPairedReadPipeline> pipeline) {
            return [pipeline,preparation](RawFragment&& raw, StageWorkspace& workspace,
                       LegacyRandomState& rng) -> Result<FragmentEffects> {
                if (raw.layout != Layout::PE || !raw.mates[0] || !raw.mates[1])
                    return Failure{ErrorKind::Input, Stage::Input, raw.id, 1,
                                   "invalid paired FASTQ fragment"};
                auto& first = *raw.mates[0];
                auto& second = *raw.mates[1];
                auto read = preparePairedFastq(std::move(first.header), std::move(first.sequence),
                    std::move(*first.quality), std::move(second.header), std::move(second.sequence),
                    std::move(*second.quality), raw.id.ordinal, preparation);
                read.original.id=raw.id;
                return pipeline->computePair(std::move(read), workspace, rng);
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
        auto report = checked(runParallelAlignment(*source, *sink, sam_header,
            sj_config, *reporting.view().metadata, options.threads, 1ULL<<20,
            std::move(workspace),std::move(compute),options.align.random_seed));
        if (chim) chim->finish(options.command_line);
        return PairedSamReport{report.fragments,report.sam_records,
            std::chrono::duration<double>(coarse_started-initialization_started).count(),
            std::chrono::duration<double>(std::chrono::steady_clock::now()-coarse_started).count()};
    } catch (const std::exception& error) {
        return Failure{ErrorKind::Internal, Stage::Finish, {}, 1, error.what()};
    }
}

} // namespace krinon::star2711b
