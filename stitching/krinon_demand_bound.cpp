#include "krinon_demand_stitch.hpp"
#include <algorithm>
#include <cmath>
namespace krinon::star2711b::krinon_demand {
thread_local Observer observer=nullptr;
bool applicableScore(const ScoreConfig& s,const StitchCommonConfig& c){
 if(!krinon_stitch::scoreBoundApplicable(s)||!std::isfinite(s.scoreGenomicLengthLog2scale)||s.scoreGenomicLengthLog2scale < -1e6||c.outFilterMultimapScoreRange<0||!std::isfinite(c.outFilterMismatchNoverLmax)||c.outFilterMismatchNoverLmax<0||c.outFilterMismatchNoverLmax>1)return false;
 for(auto v:{s.scoreGap,s.scoreGapNoncan,s.scoreGapGCAG,s.scoreGapATAC,s.scoreDelOpen,s.scoreDelBase,s.scoreInsOpen,s.scoreInsBase,s.scoreStitchSJshift,s.sjdbScore})if(std::abs(std::int64_t(v))>1000000)return false;
 return true;
}
bool applicableInput(const GenomeReferenceData& ref,const MappingRead& r,const WindowBatch& windows,const ScoreConfig& s){
 const auto L=r.budget.legacy_Lread;const auto genome=ref.starGenome();
 if(r.mates.size()!=1||!L||L>650||r.budget.mismatch_limit>L||r.encoded[0].size()<L||r.encoded[2].size()<L)return false;
 const auto interval=r.mates[0].combined_forward_interval;if(interval.begin.value!=0||interval.end.value!=L)return false;
 for(const auto& w:windows.windows){
  if(!w.alive||w.seeds.empty())continue;
  if(w.seeds.size()>16384||w.chromosome.value>=ref.storage().metadata.chromosomes.size()||static_cast<unsigned>(w.orientation)>1||(w.last_anchor&&*w.last_anchor>=w.seeds.size()))return false;
  std::uint64_t begin=UINT64_MAX,end=0;
  for(const auto& p:w.seeds){
   if(p.mate!=MateId::First||!p.length||p.read_start.value>=L||p.length>L-p.read_start.value||p.genome_start.value>=genome.size()||p.length>genome.size()-p.genome_start.value)return false;
   if(p.sjdb.encoded()!=krinon_stitch::absent&&p.sjdb.encoded()>=ref.junctions().size())return false;
   begin=std::min(begin,p.genome_start.value);end=std::max(end,p.genome_start.value+p.length);
  }
  const auto span=end-begin;if(span>std::uint64_t(INT32_MAX)-2048)return false;
  // A conservative envelope for all legacy signed-score arithmetic. Read-tail
  // rewrites may charge two mismatches per covered base per join. Gap base costs
  // telescope over monotonically increasing endpoints; opens need a new block.
  std::int64_t penalty=std::int64_t(2*L*w.seeds.size());
  penalty+=std::int64_t(span+L)*std::abs(std::int64_t(s.scoreDelBase));
  penalty+=std::int64_t(L)*std::abs(std::int64_t(s.scoreInsBase));
  for(auto v:{s.scoreGap,s.scoreGapNoncan,s.scoreGapGCAG,s.scoreGapATAC,s.scoreDelOpen,s.scoreInsOpen,s.sjdbScore})penalty+=20*std::abs(std::int64_t(v));
  penalty+=std::int64_t(std::ceil(std::abs(s.scoreGenomicLengthLog2scale)*64));
  // Leaves room for BOTH forced-end -999999999 sentinels in finish().
  if(penalty>100000000)return false;
 }
 return true;
}
std::int64_t pathUpper(const krinon_stitch::PathState& p,std::uint64_t L,std::size_t count,Score bonus,std::int64_t left){
 if(!L||p.read_end>=L||p.last_seed>=count||p.blocks>krinon_stitch::block_capacity||left<0||bonus<0)return INT64_MAX;
 const auto junctions=std::min<std::uint64_t>(krinon_stitch::block_capacity-p.blocks,count-1-p.last_seed);
 const __int128 value=__int128(p.score)+left+(L-1-p.read_end)+__int128(bonus)*junctions;
 if(value>INT64_MAX)return INT64_MAX;
 return value>0?std::int64_t(value):0;
}
std::int64_t tightenLeft(const krinon_stitch::TransitionEngine& e,const krinon_stitch::PathState& p,LeftFlank& f,std::int64_t needed,std::uint64_t* scanned){
 if(f.remaining==krinon_stitch::absent)f.remaining=std::min(p.first_read,p.first_genome);
 const auto upper=[&]{return std::max(f.peak,f.score+std::int64_t(f.remaining));};
 while(f.remaining&&f.peak<needed&&upper()>=needed){
  const auto r=p.first_read-1-f.scanned,g=p.first_genome-1-f.scanned;
  const auto reference=e.genome[g],query=e.sequence[r];++f.scanned;--f.remaining;if(scanned)++*scanned;
  if(reference==BaseCode::GenomePadding||query==BaseCode::MateSpacer){f.remaining=0;break;}
  if(static_cast<unsigned>(reference)<4&&static_cast<unsigned>(query)<4){f.score+=reference==query?1:-1;f.peak=std::max(f.peak,f.score);}
 }
 return upper();
}
}
