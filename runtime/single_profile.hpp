#pragma once

#include "alignment_scheduler.hpp"
#include "single_alignment.hpp"
#include "../pipeline/single_end/pipeline.hpp"
#include "../reads/fastq_prepare.hpp"

namespace krinon::star2711b {

// Borrow the same kernels as the main pipeline, but time each stage separately.
// The caller can release the index as soon as the profiled workers have joined.
struct SingleStageProfile {
    const ISeedFinder& finder;
    const IWindowBuilder& builder;
    const ISingleStitcher& stitcher;
    const IAlignmentSelector& selector;
    const ISingleSamProjector& projector;
    ReferenceView reference;
    const SingleCandidateMappingConfig& mapping;
    const SinglePipelineConfig& pipeline;
    const SamConfig& sam;
    FastqPreparation preparation;

    std::vector<WorkerAlignmentReduction> run(IReadSource&, IOutputSink&, std::span<const std::byte> header,
                                              unsigned threads, std::uint32_t random_seed,
                                              SingleSamReport&) const;
};

} // namespace krinon::star2711b
