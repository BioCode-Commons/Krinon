#pragma once

#include "align_config.hpp"
#include "../reads/fastq_prepare.hpp"
#include "quant_sink.hpp"
#include "sam_sink.hpp"
#include "variant_mapping.hpp"
#include "../chimeric/detector.hpp"
#include "../common/compatibility_limits.hpp"
#include "../reference/genome.hpp"
#include "../seed_search/star_search.hpp"

#include <chrono>
#include <limits>
#include <stdexcept>
#include <utility>

namespace krinon::star2711b::alignment {

inline constexpr CompatibilityLimits limits{.max_combined_read_length = 650,
                                            .max_name_length = 1024,
                                            .max_blocks = 20,
                                            .max_multimaps = 10000,
                                            .max_sj_repeat_search = 255};
inline constexpr WorkspaceBudget budget{.scratch_bytes_max = std::numeric_limits<std::uint64_t>::max(),
                                        .hit_page_size = 128};
inline constexpr std::uint64_t target_batch_bytes = 1ULL << 20;

// The two public run functions translate setup exceptions back to Failure.
template <class T> T checked(Result<T> value) {
    if (auto* error = std::get_if<Failure>(&value)) throw std::runtime_error(error->message);
    return std::get<T>(std::move(value));
}

inline void checked(Status value) {
    if (auto* error = std::get_if<Failure>(&value)) throw std::runtime_error(error->message);
}

inline std::shared_ptr<const SeedSearchPlan> makeSeedPlan(SeedConfig config, bool ordered_multihits) {
    const SeedDeliveryContract delivery{
        SeedContract::Star2711bEquivalent,   HitOrder::Star2711b, true, true, true, 1,
        std::string(star_seed_search_domain)};
    config.ordered_multihits = ordered_multihits;
    return std::make_shared<SeedSearchPlan>(SeedSearchPlan{delivery, {}, config, {}});
}

inline std::string outputPrefix(const auto& options) {
    return options.outFileNamePrefix.value_or(options.output_sam.string() + ".");
}

inline std::unique_ptr<chimeric::Detector> makeDetector(const auto& options,
                                                        const GenomeReferenceData& reference) {
    auto settings = options.align.chim;
    if (!settings.minimum) return {};
    settings.outer_template = options.output.outer_template;
    settings.solo = options.quant.solo.enabled;
    settings.intron_max = options.align.stitch.common.alignIntronMax;
    settings.mate_gap_max = options.align.stitch.alignMatesGapMax;
    const auto& storage = reference.storage();
    return std::make_unique<chimeric::Detector>(settings, options.align.score, storage.forward,
                                                storage.metadata, outputPrefix(options),
                                                options.attributes.group_ids);
}

inline SamConfig projectionConfig(const auto& options) {
    auto sam = defaultStarSamConfig();
    sam.unmapped_within = options.outSAMunmappedWithin;
    sam.outSAMorder = options.outSAMorder;
    // Quantification and unmapped FASTX output also consume projected records.
    sam.enabled = options.output.enabled() || options.quant.enabled() || options.attributes.fastx;
    return sam;
}

// Header fields are added after the projection settings were copied into the pipeline.
inline auto openSamHeader(const auto& options, SamConfig& sam, ReferenceView search,
                          ReferenceView reporting, chimeric::Detector* chim) {
    options.attributes.header(sam);
    sam.command_line_full = options.command_line;
    sam.command_line_user = sam.command_line_full;
    const BaselineIdentity baseline{"2.7.11b", {}, {}, {}, {}, {}};
    auto sam_header = checked(encodeSamHeader(*reporting.metadata, sam, baseline));
    if (chim)
        chim->openRecords(search, options.attributes, defaultStarSamConfig(), outputPrefix(options),
                          sam_header);
    return sam_header;
}

struct AlignmentIO {
    std::unique_ptr<IReadSource> source;
    std::unique_ptr<IOutputSink> sink;
};

// FASTQ, streaming and SAM/BAM sources all use the same group order. Attach
// the SAM writer before quantification so counting sees untruncated records.
inline AlignmentIO openAlignmentIO(const auto& options, Layout layout, InputGroup first,
                                   ReferenceView reporting,
                                   std::chrono::system_clock::time_point job_started) {
    if (options.io_backend != "pread" && options.io_backend != "mmap" && options.io_backend != "buffered")
        throw std::runtime_error("unknown FASTQ IO backend");

    InputSpec input{layout, {}, {}, {}};
    input.groups.reserve(1 + options.more_inputs.size());
    input.groups.push_back(std::move(first));
    for (const auto& group : options.more_inputs)
        input.groups.push_back(InputGroup{group});
    input.readMapNumber = options.read_limit;
    input.separators = options.attributes.separators;
    input.readFilesCommand = options.reads.command;
    input.quality_shift = options.reads.quality_shift;
    input.capture_originals = options.attributes.fastx;
    addBarcodeInputs(input, options.quant.solo, options.reads);
    auto source = checked(openReadSource(input));

    const auto mapping_started = std::chrono::system_clock::now();
    OutputFiles files{options.output_sam, job_started, mapping_started, options.outFileNamePrefix,
                      options.align.sj.enabled};
    auto sink =
        checked(openAlignmentSink(std::move(files), options.output, *reporting.metadata, options.threads));
    addSamOptions(sink, options.attributes, reporting, outputPrefix(options), layout == Layout::SE ? 1 : 2);
    addQuantification(sink, options, reporting);
    return {std::move(source), std::move(sink)};
}

// Move the last pipeline owners into the scheduler. It releases them before
// sorted BAM output starts using its memory budget. WASP may need a distinct
// pipeline without chimeric detection or overlap refinement.
template <class Pipeline>
ParallelAlignReport runWorkers(AlignmentIO& io, std::span<const std::byte> header, const auto& options,
                               FastqPreparation preparation, const ReferenceMetadata& search,
                               const ReferenceMetadata& reporting, std::shared_ptr<const Pipeline> pipeline,
                               std::shared_ptr<const Pipeline> remap,
                               FragmentComputer (*make_computer)(std::shared_ptr<const Pipeline>,
                                                                 FastqPreparation)) {
    WorkspaceFactory workspace = [pipeline] { return pipeline->createWorkspace(budget); };
    WorkspaceFactory retry_workspace;
    FragmentComputer retry;
    if (remap) {
        retry_workspace = [remap] { return remap->createWorkspace(budget); };
        retry = make_computer(std::move(remap), preparation);
    }
    auto compute =
        withVariants(options.attributes, search, workspace, make_computer(std::move(pipeline), preparation),
                     std::move(retry_workspace), std::move(retry));
    return checked(runParallelAlignment(*io.source, *io.sink, header, options.align.sj, reporting,
                                        options.threads, target_batch_bytes, std::move(workspace),
                                        std::move(compute), options.align.random_seed));
}

} // namespace krinon::star2711b::alignment
