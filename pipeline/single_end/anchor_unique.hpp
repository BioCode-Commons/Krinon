#pragma once
#include "full_unique.hpp"
#include "../../seed_search/anchor_unique.hpp"
namespace krinon::star2711b {
struct AnchorUniqueAudit {
 AnchorUniqueProbe probe;
 std::uint64_t seed_ns=0,window_ns=0,stitch_ns=0;
 std::uint64_t single_window_ns=0,single_stitch_ns=0,postcondition_ns=0,management_ns=0;
};
Status makeAnchorUniqueWindow(const AnchorUniqueHit&,const GenomeReferenceData&,const WindowConfig&,WindowBatch&);
bool anchorUniquePostcondition(const AnchorUniqueHit&,const MappingRead&,const CandidateSet&) noexcept;
// Synchronous only. Null batch explicitly means this successful shadow did not build windows.
// The visitor must not retain any reference after returning.
using AnchorShadowWindowVisitor=Status(*)(void*,const WindowBatch*);
class AnchorUniqueMapper:public ISingleCandidateMapper {
public:
 virtual Status visitShadowWindows(StageWorkspace&,FragmentId expected,void*,AnchorShadowWindowVisitor)const=0;
 virtual Status mapMeasured(const SingleMappingRead&,StageWorkspace&,CandidateSet&,AnchorUniqueAudit&)const=0;
 virtual Status mapShadow(const SingleMappingRead&,StageWorkspace&,CandidateSet& baseline,CandidateSet& alternate,AnchorUniqueAudit&)const=0;
};
Result<std::shared_ptr<const ISingleCandidateMapper>> makeAnchorUniqueMapper(ReferenceLease,std::shared_ptr<const ISeedFinder>,std::shared_ptr<const IWindowBuilder>,std::shared_ptr<const ISingleStitcher>,const SingleCandidateMappingConfig&,const SelectionConfig&,bool truly_single_end);
}
