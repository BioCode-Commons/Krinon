#pragma once
#include "pipeline.hpp"
#include "resolved_table.hpp"
#include <iosfwd>
namespace krinon::star2711b {
enum class ResolvedReuseMode {Off,On,Shadow};
struct ResolvedReuseConfig {
 ResolvedReuseMode mode=ResolvedReuseMode::Off;
 resolved_detail::TableConfig table{}; // Production fixed; reduced only in bounded fixtures.
 std::filesystem::path mismatch_file;
};
class ResolvedReusePipeline final:public ISingleReadPipeline {
public:
 ResolvedReusePipeline(std::shared_ptr<const ISingleReadPipeline>,ReferenceLease,
  std::shared_ptr<const ISingleSamProjector>,SinglePipelineConfig,ResolvedReuseConfig);
 ~ResolvedReusePipeline()override;
 std::string_view backendId()const noexcept override;
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget&)const override;
 Result<FragmentEffects> computeSingle(PreparedSingleRead&&,StageWorkspace&,LegacyRandomState&)const override;
 Result<SingleReadComputation> traceSingle(PreparedSingleRead&&,StageWorkspace&,LegacyRandomState&)const override;
 void writeReport(std::ostream&)const;
private:struct Impl;std::unique_ptr<Impl> impl_;
};
ResolvedReuseMode resolvedReuseModeFromEnvironment();
// Runtime must establish the native full-unique/byte binding, true SE, deterministic
// defaults, <=32 workers, and the production FASTQ preparer before allocating.
Result<std::shared_ptr<const ISingleReadPipeline>> bindResolvedReuse(
 std::shared_ptr<const ISingleReadPipeline>,ReferenceLease,std::shared_ptr<const ISingleSamProjector>,
 const SinglePipelineConfig&,ResolvedReuseConfig,bool audited_production_binding);
}
