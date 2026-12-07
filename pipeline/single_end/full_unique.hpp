#pragma once
#include "mapping_interface.hpp"
#include "../../seed_search/full_unique.hpp"
#include "../../selection/config.hpp"
namespace krinon::star2711b {
enum class FullUniqueMode { Shadow, Legacy, Normal };
struct FullUniqueAudit {
 FullUniqueProbe probe;
 std::uint64_t seed_ns=0,window_ns=0,stitch_ns=0,single_ns=0,dispatch_ns=0;
};
bool fullUniqueStitchLimitsSupported(const SingleStitchConfig&,const CompatibilityLimits&);
Status makeFullUniqueWindow(const FullUniqueHit&,const GenomeReferenceData&,const WindowConfig&,WindowBatch&);
class FullUniqueMapper : public ISingleCandidateMapper {
public:
 virtual Status mapMeasured(const SingleMappingRead&,StageWorkspace&,CandidateSet&,FullUniqueAudit&) const=0;
 virtual Status mapShadow(const SingleMappingRead&,StageWorkspace&,CandidateSet& baseline,CandidateSet& hypothetical,FullUniqueAudit&) const=0;
};
Result<std::shared_ptr<const ISingleCandidateMapper>> makeFullUniqueMapper(
 ReferenceLease,std::shared_ptr<const ISeedFinder>,std::shared_ptr<const IWindowBuilder>,
 std::shared_ptr<const ISingleStitcher>,const SingleCandidateMappingConfig&,const SelectionConfig&,bool truly_single_end,FullUniqueMode mode=FullUniqueMode::Shadow);
}
