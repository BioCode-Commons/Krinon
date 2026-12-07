#pragma once
#include "pipeline.hpp"
#include <atomic>
namespace krinon::star2711b {
enum class SeInterleaveMode { Off, Four };
Result<SeInterleaveMode> seInterleaveFromEnvironment();
using OrderedEffects = Status (*)(void *, FragmentEffects &&);
class IInterleavedSinglePipeline {
  public:
    virtual ~IInterleavedSinglePipeline() = default;
    virtual Status computeBatch(ReadBatch &, StageWorkspace &, LegacyRandomState &, void *,
                                OrderedEffects, const std::atomic<bool> &) const = 0;
};
Result<std::shared_ptr<const ISingleReadPipeline>>
bindInterleavedSinglePipeline(ReferenceLease, SingleKernelBundle, const SinglePipelineConfig &,
                              std::shared_ptr<const ISingleReadPipeline> original, SeInterleaveMode,
                              bool runtime_eligible);
struct InterleavedObjectBudget {
    std::size_t fixed, seed_buffers, prepared_buffers, metadata, effect_buffers, reallocation,
        locals, messages, shared;
    std::size_t worker() const noexcept {
        return fixed + seed_buffers + prepared_buffers + metadata + effect_buffers + reallocation +
               locals + messages;
    }
};
InterleavedObjectBudget interleavedObjectBudget() noexcept;
std::size_t interleavedEffectsBytes(const FragmentEffects &);
} // namespace krinon::star2711b
