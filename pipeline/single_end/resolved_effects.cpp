#include "resolved_codec.hpp"
#include <tuple>
namespace krinon::star2711b::resolved_detail {
namespace {
bool fragment(FragmentId a,FragmentId b){return a.file_group==b.file_group&&a.ordinal==b.ordinal;}
template<class A,class B,class F>bool list(const A& a,const B& b,F equal){if(a.size()!=b.size())return false;for(std::size_t i=0;i<a.size();++i)if(!equal(a[i],b[i]))return false;return true;}
}
bool equalEffects(const FragmentEffects& a,const FragmentEffects& b){
 if(!fragment(a.fragment,b.fragment)||!fragment(a.junctions.fragment,b.junctions.fragment))return false;
 if(!list(a.junctions.ordered,b.junctions.ordered,[](const auto& x,const auto& y){return std::tie(x.key.start.value,x.key.gap,x.strand,x.motif,x.annotation,x.overhang,x.unique_fragment)==std::tie(y.key.start.value,y.key.gap,y.strand,y.motif,y.annotation,y.overhang,y.unique_fragment);}))return false;
 const auto& x=a.output;const auto& y=b.output;
 if(std::tie(x.disposition.mate_mapped,x.disposition.legacy_unmap_type_after_output,x.disposition.count_as_unmapped_all)!=std::tie(y.disposition.mate_mapped,y.disposition.legacy_unmap_type_after_output,y.disposition.count_as_unmapped_all))return false;
 if(!list(x.unmapped,y.unmapped,[](const auto& u,const auto& v){return u.mate==v.mate&&u.encoded_record==v.encoded_record;}))return false;
 if(!list(x.records,y.records,[](const SamRecord& u,const SamRecord& v){
  if(!fragment(u.fragment,v.fragment)||std::tie(u.mate,u.alignment_ordinal,u.qname,u.flag,u.rname,u.position_1based,u.mapq,u.rnext,u.mate_position_1based,u.template_length,u.sequence,u.quality)!=std::tie(v.mate,v.alignment_ordinal,v.qname,v.flag,v.rname,v.position_1based,v.mapq,v.rnext,v.mate_position_1based,v.template_length,v.sequence,v.quality))return false;
  return list(u.cigar,v.cigar,[](const auto& p,const auto& q){return p.length==q.length&&p.operation==q.operation;})&&list(u.tags,v.tags,[](const auto& p,const auto& q){return p.tag==q.tag&&p.type==q.type&&p.encoded_value==q.encoded_value;});}))return false;
 const auto& u=a.statistics;const auto& v=b.statistics;
 if(std::tie(u.reads,u.read_bases,u.mapped_unique,u.mapped_multiple,u.mapped_bases,u.mismatches,u.insertion_count,u.deletion_count,u.insertion_bases,u.deletion_bases,u.mapped_portion,u.splices_by_motif,u.annotated_splices,u.unmapped_other,u.unmapped_short,u.unmapped_mismatch,u.unmapped_multi,u.unmapped_all)!=std::tie(v.reads,v.read_bases,v.mapped_unique,v.mapped_multiple,v.mapped_bases,v.mismatches,v.insertion_count,v.deletion_count,v.insertion_bases,v.deletion_bases,v.mapped_portion,v.splices_by_motif,v.annotated_splices,v.unmapped_other,v.unmapped_short,v.unmapped_mismatch,v.unmapped_multi,v.unmapped_all))return false;
 for(unsigned i=0;i<2;++i)if(!list(a.quality.by_mate[i],b.quality.by_mate[i],[](const auto& p,const auto& q){return p.value==q.value&&p.count==q.count;}))return false;
 return true;
}
}
