#pragma once
#include "pipeline.hpp"
#include <atomic>
namespace krinon::star2711b {
enum class SeInterleaveMode { Off, Four };
// Internal batch policy, selected once at binding; no additional environment knob.
enum class InterleavedSchedule { StageV1, ProgressV2 };
Result<SeInterleaveMode> seInterleaveFromEnvironment();
using OrderedEffects=Status(*)(void*,FragmentEffects&&);
struct InterleavedBatchAudit {
    std::uint64_t admitted=0,completed=0,refilled=0,backpressure_steps=0,scalar_fallbacks=0;
    std::uint64_t management_passes=0; // Small-test audit only, one per outer pass.
    std::size_t maximum_ready=0,maximum_active=0;
    std::vector<std::size_t> completion_order; // Only supplied by small tests.
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
    bool aggregate_only=false; // Existing small tests keep their complete trace.
    std::uint64_t batch_ns=0,normal_ns=0,pinned_ns=0,callback_normal_ns=0,callback_pinned_ns=0,completion_ns=0,scalar_ns=0;
    std::uint64_t batch_scopes=0,progress_scopes=0,completion_scopes=0,scalar_scopes=0;
    std::uint64_t whole_reads=0,pair_reads=0,regular_reads=0,callback_attempts=0,emitted=0;
    std::array<std::uint64_t,4> normal_steps{};
    std::uint64_t clockReads()const noexcept{return 2*(batch_scopes+progress_scopes+completion_scopes+scalar_scopes+callback_attempts);}
    bool successful(std::uint64_t reads)const noexcept {
        return normal_ns>=callback_normal_ns&&pinned_ns>=callback_pinned_ns&&
            batch_ns>=normal_ns+pinned_ns+completion_ns+scalar_ns&&
            whole_reads+pair_reads+regular_reads==completed&&admitted==completed&&
            completed+scalar_fallbacks==reads&&emitted==reads&&
            completion_scopes==completed&&progress_scopes==completed&&scalar_scopes==scalar_fallbacks&&batch_scopes==1;
    }
#endif
};
class IInterleavedSinglePipeline {
public:
    virtual ~IInterleavedSinglePipeline()=default;
    virtual Status computeBatch(ReadBatch&,StageWorkspace&,LegacyRandomState&,
        void*,OrderedEffects,const std::atomic<bool>&,InterleavedBatchAudit* =nullptr)const=0;
};
Result<std::shared_ptr<const ISingleReadPipeline>> bindInterleavedSinglePipeline(
    ReferenceLease,SingleKernelBundle,const SinglePipelineConfig&,
    std::shared_ptr<const ISingleReadPipeline> original,SeInterleaveMode,
    bool runtime_eligible);
// Typed internal/test entry; the original six-argument binding selects V2.
Result<std::shared_ptr<const ISingleReadPipeline>> bindInterleavedSinglePipelineWithSchedule(
    ReferenceLease,SingleKernelBundle,const SinglePipelineConfig&,
    std::shared_ptr<const ISingleReadPipeline> original,SeInterleaveMode,
    bool runtime_eligible,InterleavedSchedule);
// Capacity-based owned effects accounting, used by budget/lifecycle oracles.
// Small-test layout facts: workspace, batch storage, one embedded lane.
std::array<std::size_t,3> interleavedPipelineObjectSizes() noexcept;
struct InterleavedObjectBudget {
    std::size_t fixed,seed_buffers,prepared_buffers,metadata,effect_buffers,reallocation,locals,messages,shared;
    std::size_t worker()const noexcept{return fixed+seed_buffers+prepared_buffers+metadata+effect_buffers+reallocation+locals+messages;}
};
InterleavedObjectBudget interleavedObjectBudget() noexcept;
std::size_t interleavedEffectsBytes(const FragmentEffects&);
}
