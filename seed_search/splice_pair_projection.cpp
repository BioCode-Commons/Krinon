#include "splice_pair.hpp"
#include <limits>
namespace krinon::star2711b {
const char* splicePairReasonName(SplicePairReason r) noexcept {
 constexpr const char* names[]={"unsupported","read_guard","old_accept","split","whole","multiple","short","projection","reverse_match","coverage","direction","geometry","window","postcondition","accepted"};
 return unsigned(r)<unsigned(SplicePairReason::Count)?names[unsigned(r)]:"invalid";
}
SplicePairReason projectSplicePair(const GenomeReferenceData& ref,std::uint64_t p,std::uint64_t P,std::uint64_t q,std::uint64_t Q,std::uint64_t L,const SplicePairLimits& limits,SplicePairHit& h) noexcept {
 if(L>255||P<14||Q<14||P>=L||Q>=L)return SplicePairReason::Short;
 if(P+Q<L)return SplicePairReason::Coverage;
 if(ref.storage().forward.size()>(std::numeric_limits<std::uint64_t>::max()-40)/2)return SplicePairReason::Projection;
 h={};h.length=L;
 if(projectFullUnique(ref,p,P,h.prefix)!=FullUniqueReason::Eligible||projectFullUnique(ref,q,Q,h.reverse)!=FullUniqueReason::Eligible)return SplicePairReason::Projection;
 if(h.prefix.chromosome.value!=h.reverse.chromosome.value||h.prefix.orientation==h.reverse.orientation)return SplicePairReason::Direction;
 h.orientation=h.prefix.orientation;
 if(h.orientation==Orientation::Forward){h.right_read_start=L-Q;}
 else {h.right_read_start=L-P;}
 const auto a=h.left().genome_start.value,b=h.right().genome_start.value,r=h.right_read_start;
 if(b<=a||!r||b-a<=r||b+h.right().length<=a+h.left().length)return SplicePairReason::Geometry;
 h.intron=(b-a)-r;
 if(h.intron<limits.intron_min||(limits.intron_max&&h.intron>limits.intron_max))return SplicePairReason::Geometry;
 if(limits.bin_bits>=64||limits.chromosome_bin_bits>=64-limits.bin_bits)return SplicePairReason::Window;
 const auto left=a>>limits.bin_bits,right=b>>limits.bin_bits;
 if(right>=limits.bin_count||right-left>limits.anchor_distance)return SplicePairReason::Window;
 return SplicePairReason::Accepted;
}
}
