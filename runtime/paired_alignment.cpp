#include "../pipeline/single_end/interleaved_pipeline.hpp"
#include <cstdlib>
#include <cstdio>
#include "defaults.hpp"
#include "../pipeline/single_end/candidate_reuse.hpp"
#include "../reads/fastq_prepare.hpp"
#include "paired_alignment.hpp"
#include "../seed_search/star_search.hpp"
#include "../window/star_window.hpp"
#include "../stitching/paired_stitch.hpp"
#include "../pipeline/paired_end/mapping_interface.hpp"
#include "../selection/star_select.hpp"
#include "../sam/star_paired.hpp"
#include "../pipeline/paired_end/pipeline.hpp"
#include "../output/sink.hpp"
#include "../splice_junction/star_junction.hpp"
#include "../statistics/interface.hpp"
#include "alignment_scheduler.hpp"

#include <algorithm>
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

Result<PairedSamReport> runPairedSam(const PairedSamOptions& options) {
    const auto initialization_started=std::chrono::steady_clock::now();
    try {
        const auto interleave_mode=checked(seInterleaveFromEnvironment());
        if(interleave_mode==SeInterleaveMode::Four)std::fprintf(stderr,"se_interleave requested=4 actual=off reason=paired_end\n");
        const auto* resolved_setting=std::getenv("KRINON_RESOLVED_REUSE");
        const std::string_view resolved_mode=resolved_setting?resolved_setting:"off";
        if(resolved_mode!="off"&&resolved_mode!="on"&&resolved_mode!="shadow")throw std::runtime_error("KRINON_RESOLVED_REUSE must be off, on, or shadow");
        if(resolved_mode!="off")std::fprintf(stderr,"resolved_reuse requested=enabled actual=off reason=paired_end\n");
        const auto* candidate_setting=std::getenv("KRINON_SE_CANDIDATE");
        const std::string_view candidate_mode=candidate_setting?candidate_setting:"legacy";
        if(candidate_mode!="legacy"&&candidate_mode!="full-unique"&&candidate_mode!="anchor-unique"&&candidate_mode!="anchor-pair"&&candidate_mode!="splice-pair")throw std::runtime_error("KRINON_SE_CANDIDATE must be legacy, full-unique, anchor-unique, anchor-pair or splice-pair");
        if(candidate_mode=="splice-pair")std::fprintf(stderr,"splice_pair requested=splice-pair actual=legacy reason=paired_end\n");
        if(candidate_mode=="anchor-pair")std::fprintf(stderr,"anchor_pair requested=anchor-pair actual=legacy reason=paired_end\n");
        if(candidate_mode=="anchor-unique")std::fprintf(stderr,"anchor_unique requested=anchor-unique actual=legacy reason=paired_end\n");
        if(candidate_mode=="full-unique")std::fprintf(stderr,"full_unique requested=full-unique actual=legacy reason=paired_end\n");
        if (candidateReuseModeFromEnvironment()!=CandidateReuseMode::Off)
            throw std::runtime_error("candidate reuse supports audited native SE only");
        if (options.outSAMorder != "Paired")
            throw std::runtime_error("input-order output has been removed; use Paired");
        if (!options.threads || options.threads > 256)
            throw std::runtime_error("invalid worker count");
        checked(requireAvailableStitchBackend(options.mapping_backends.stitch));
        const auto job_started = std::chrono::system_clock::now();
        auto reference=checked(loadGenomeReference(options.genome_dir));
        SuffixArrayIndexBackend backend({}, options.mapping_backends.seed != "krinon");
        SearchIndexRequest request{"krinon-sa",options.genome_dir/"index.sa",{}};
        auto index = checked(backend.load(request, reference));
        const SeedDeliveryContract delivery{SeedContract::Star2711bEquivalent,
            HitOrder::Star2711b, true, true, true, 1,
            std::string(star_seed_search_domain)};
        const auto seed_config = defaultStarSeedConfig();
        auto seed_plan = std::make_shared<SeedSearchPlan>(
            SeedSearchPlan{delivery, {}, seed_config, {}});
        auto finder = checked(bindSeedBackend(options.mapping_backends.seed, options.genome_dir, index, reference, seed_plan));
        auto builder = checked(bindWindowBackend(options.mapping_backends.window, reference));
        auto stitcher = checked(bindPairedStitchBackend(options.mapping_backends.stitch, reference));
        const auto& storage = reference->storage();
        const auto win_bits = std::min<std::uint32_t>(16, storage.chromosome_bin_bits);
        const WindowConfig window_config{50, win_bits,
            storage.chromosome_bin_bits-win_bits,
            (storage.forward.size()+reference->synthetic().size())/(1ULL<<win_bits)+1,
            9, 4, 50, 10, 10000, 0, 0};
        const auto stitch_config = defaultStarPairedStitchConfig();
        const auto score = defaultStarScoreConfig();
        const CompatibilityLimits limits{650, 1024, 20, 10000, 255};
        const WorkspaceBudget budget{std::numeric_limits<std::uint64_t>::max(), 128};
        const PairedCandidateMappingConfig candidate_config{
            window_config, stitch_config, score, limits};
        auto mapper = checked(composePairedCandidateMapper(reference, finder,
            builder, stitcher, candidate_config));
        auto selector = makeStarAlignmentSelector();
        const auto selection = defaultStarSelectionConfig();
        const auto filter = defaultStarReadFilterConfig();
        auto sam = defaultStarSamConfig();
        sam.unmapped_within = options.outSAMunmappedWithin;
        sam.outSAMorder = options.outSAMorder;
        PairedSamConfig paired_sam{sam, false};
        auto projector = makeStarPairedSamProjector();
        const auto sj_config = defaultStarSjOutputConfig();
        const PairedPipelineConfig pipeline_config{selection, filter, sj_config,
            paired_sam, stitch_config, OverlapConfig{0, 0}, score, limits};
        auto pipeline = checked(composePairedPipeline(reference,
            PairedKernelBundle{mapper, {}, {}, selector, projector},
            pipeline_config));
        sam.command_line_full = options.command_line;
        sam.command_line_user = sam.command_line_full;
        const BaselineIdentity baseline{"2.7.11b", {}, {}, {}, {}, {}};
        const auto sam_header = checked(encodeSamHeader(
            *reference->view().metadata, sam, baseline));
        InputSpec input_spec{Layout::PE, {}, {}, {}};
        input_spec.groups.push_back(InputGroup{{options.mate1_fastq, options.mate2_fastq}});
        const auto& input_backend = fastqSourceBackend();
        if (options.io_backend != "pread" && options.io_backend != "mmap" && options.io_backend != "buffered")
            throw std::runtime_error("unknown FASTQ IO backend");
        auto source = checked(input_backend.open(input_spec));
        const auto mapping_started = std::chrono::system_clock::now();
        auto sink = checked(bufferedSamSinkBackend().open(
            OutputFiles{options.output_sam, job_started, mapping_started, options.outFileNamePrefix}));
        const auto coarse_started=std::chrono::steady_clock::now();
        auto report = checked(runParallelAlignment(*source, *sink, sam_header,
            sj_config, *reference->view().metadata, options.threads, 1ULL<<20,
            [pipeline, budget] { return pipeline->createWorkspace(budget); },
            [pipeline](RawFragment&& raw, StageWorkspace& workspace,
                       LegacyRandomState& rng) -> Result<FragmentEffects> {
                if (raw.layout != Layout::PE || !raw.mates[0] || !raw.mates[1])
                    return Failure{ErrorKind::Input, Stage::Input, raw.id, 1,
                                   "invalid paired FASTQ fragment"};
                auto& first = *raw.mates[0];
                auto& second = *raw.mates[1];
                auto read = preparePairedFastq(std::move(first.header), std::move(first.sequence),
                    std::move(*first.quality), std::move(second.header), std::move(second.sequence),
                    std::move(*second.quality), raw.id.ordinal);
                return pipeline->computePair(std::move(read), workspace, rng);
            }));
        return PairedSamReport{report.fragments,report.sam_records,
            std::chrono::duration<double>(coarse_started-initialization_started).count(),
            std::chrono::duration<double>(std::chrono::steady_clock::now()-coarse_started).count()};
    } catch (const std::exception& error) {
        return Failure{ErrorKind::Internal, Stage::Finish, {}, 1, error.what()};
    }
}

} // namespace krinon::star2711b
