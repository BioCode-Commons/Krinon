#pragma once
#include "pipeline.hpp"
#include "resolved_table.hpp"
#include <iosfwd>
namespace krinon::star2711b {
enum class ResolvedReuseMode { Off, On };
struct ResolvedReuseConfig {
    ResolvedReuseMode mode = ResolvedReuseMode::Off;
    resolved_detail::TableConfig table{}; // Bounded cache storage.
};
class ResolvedReusePipeline final : public ISingleReadPipeline {
  public:
    ResolvedReusePipeline(std::shared_ptr<const ISingleReadPipeline>, ReferenceLease,
                          std::shared_ptr<const ISingleSamProjector>, SinglePipelineConfig,
                          ResolvedReuseConfig);
    ~ResolvedReusePipeline() override;
    std::string_view backendId() const noexcept override;
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget &) const override;
    Result<FragmentEffects> computeSingle(PreparedSingleRead &&, StageWorkspace &,
                                          LegacyRandomState &) const override;
    Result<SingleReadComputation> traceSingle(PreparedSingleRead &&, StageWorkspace &,
                                              LegacyRandomState &) const override;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
ResolvedReuseMode resolvedReuseModeFromEnvironment();
// Compatibility binder: requests currently fall back to the complete pipeline.
Result<std::shared_ptr<const ISingleReadPipeline>>
bindResolvedReuse(std::shared_ptr<const ISingleReadPipeline>, ReferenceLease,
                  std::shared_ptr<const ISingleSamProjector>, const SinglePipelineConfig &,
                  ResolvedReuseConfig, bool audited_production_binding);
} // namespace krinon::star2711b
