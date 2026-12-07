#pragma once
#include "../../stitching/krinon_demand_stitch.hpp"
#include <algorithm>
#include <stdexcept>
#include <vector>
inline std::uint64_t demand_paths_checked=0,demand_descendants_checked=0;
// Independent unshortened scalar scan. Neither the production stop condition nor
// its incremental flank cache is used by this oracle.
inline std::int64_t independentDemandLeft(const krinon::star2711b::krinon_stitch::TransitionEngine& e,const krinon::star2711b::krinon_stitch::PathState& p){
 using namespace krinon::star2711b;
 std::int64_t running=0,best=0;
 for(std::uint64_t n=1;n<=p.first_read&&n<=p.first_genome;++n){
  const auto q=e.sequence[p.first_read-n],g=e.genome[p.first_genome-n];
  if(g==BaseCode::GenomePadding||q==BaseCode::MateSpacer)break;
  if(static_cast<unsigned>(q)<4&&static_cast<unsigned>(g)<4)running+=q==g?1:-1;
  best=std::max(best,running);
 }
 return best;
}
inline void verifyDemandDescendants(const krinon::star2711b::GenomeReferenceData& reference,const krinon::star2711b::MappingRead& read,const krinon::star2711b::AlignmentWindow& window,const krinon::star2711b::krinon_stitch::Settings& settings){
 using namespace krinon::star2711b;using namespace krinon_stitch;
 if(read.mates.size()!=1||!krinon_demand::applicableScore(settings.score,settings.common))return;
 HistoryPool histories;ExtensionCache extensions;TransitionCache transitions;histories.reset();extensions.reset();transitions.reset();
 TransitionEngine e(reference,read,window,settings,histories,extensions,transitions);std::vector<std::int64_t> ancestor_bounds;
 const auto visit=[&](auto&& self,const PathState& path)->void{
  ++demand_paths_checked;const auto left=independentDemandLeft(e,path);
  std::array<Segment,block_capacity> blocks;histories.unpack(path,blocks);
  if(blocks[0].read!=path.first_read||blocks[0].genome!=path.first_genome)throw std::runtime_error("first-seed flank changed under tail rewrite");
  const auto upper=krinon_demand::pathUpper(path,read.budget.legacy_Lread,window.seeds.size(),std::max(0,settings.score.sjdbScore),left);
  for(auto needed:{std::int64_t(-1),std::int64_t(0),left,left+1,std::int64_t(path.first_read+1)}){
   krinon_demand::LeftFlank cache;
   const auto bound=krinon_demand::tightenLeft(e,path,cache,needed);
   if(bound<left)throw std::runtime_error("incremental left upper below independent peak");
   const auto tightened=krinon_demand::tightenLeft(e,path,cache,left+1);
   if(tightened!=left)throw std::runtime_error("left scan failed to prove exact below-threshold peak");
  }
  ancestor_bounds.push_back(upper);
  if(const auto done=finishPathForOracle(path,e))for(auto bound:ancestor_bounds){++demand_descendants_checked;if(*done>bound)throw std::runtime_error("completed descendant score exceeds ancestor path upper");}
  for(std::uint32_t j=path.last_seed+1;j<window.seeds.size();++j){PathState next;if(!e.join(path,j,geometry(window.seeds[path.last_seed],window.seeds[j]),next))continue;
   const auto bonus=next.blocks>path.blocks?std::max(0,settings.score.sjdbScore):0;
   if(std::int64_t(next.score)-path.score>std::int64_t(next.read_end-path.read_end)+bonus)throw std::runtime_error("join gain exceeds new coverage plus block reward");
   self(self,next);
  }
  ancestor_bounds.pop_back();
 };
 for(std::uint32_t i=0;i<window.seeds.size();++i)visit(visit,initialPath(window,i));
}
