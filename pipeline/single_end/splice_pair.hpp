#pragma once
#include "anchor_pair.hpp"
#include "../../seed_search/splice_pair.hpp"
namespace krinon::star2711b {
struct SplicePairAudit {
 SplicePairProbe probe;
 std::uint64_t seed_ns=0,window_ns=0,stitch_ns=0;
 std::uint64_t old_window_ns=0,old_stitch_ns=0,old_postcondition_ns=0;
 std::uint64_t single_window_ns=0,single_stitch_ns=0,postcondition_ns=0,management_ns=0;
 bool timing_valid=true;
};
Status makeSplicePairWindow(const SplicePairHit&,const GenomeReferenceData&,const WindowConfig&,WindowBatch&);
bool splicePairPostcondition(const SplicePairHit&,const MappingRead&,const CandidateSet&) noexcept;
class SplicePairMapper:public ISingleCandidateMapper {
public:
 virtual Status mapMeasured(const SingleMappingRead&,StageWorkspace&,CandidateSet&,SplicePairAudit&)const=0;
 virtual Status mapShadow(const SingleMappingRead&,StageWorkspace&,CandidateSet&,CandidateSet&,SplicePairAudit&)const=0;
 virtual Status visitShadowWindows(StageWorkspace&,FragmentId,void*,AnchorShadowWindowVisitor)const=0;
};
Result<std::shared_ptr<const ISingleCandidateMapper>> makeSplicePairMapper(ReferenceLease,std::shared_ptr<const ISeedFinder>,std::shared_ptr<const IWindowBuilder>,std::shared_ptr<const ISingleStitcher>,const SingleCandidateMappingConfig&,const SelectionConfig&,bool);
}
