#include "krinon_compact_direct.hpp"
#include <cassert>
namespace krinon::star2711b::krinon_stitch {
namespace {
Counts difference(Counts a,const Counts& b){
 a.matches-=b.matches;a.mismatches-=b.mismatches;a.gaps-=b.gaps;a.gap_bases-=b.gap_bases;
 a.deletions-=b.deletions;a.deletion_bases-=b.deletion_bases;a.insertions-=b.insertions;a.insertion_bases-=b.insertion_bases;a.unique-=b.unique;a.anchors-=b.anchors;return a;
}
void accumulate(Counts& a,const Counts& b){
 a.matches+=b.matches;a.mismatches+=b.mismatches;a.gaps+=b.gaps;a.gap_bases+=b.gap_bases;
 a.deletions+=b.deletions;a.deletion_bases+=b.deletion_bases;a.insertions+=b.insertions;a.insertion_bases+=b.insertion_bases;a.unique+=b.unique;a.anchors+=b.anchors;
}
}
DirectStep DirectTransitions::record(const PathState& from,const PathState& to,const HistoryPool& histories){
 charge(from.blocks!=to.blocks);
 DirectTransition d{to.last,difference(to.counts,from.counts),absent,from.last.length,to.read_end,to.genome_end,to.last_seed,to.score-from.score};
#ifndef NDEBUG
 if(!owner_){owner_=&histories;epoch_=histories.epoch();}
 assert(validOwnerForOracle(histories));
 assert(to.blocks==from.blocks||to.blocks==from.blocks+1);
#endif
 if(from.blocks!=to.blocks){
  assert(to.history!=absent&&histories.parentOf(to.history)==from.history);
  d.former=to.history;
 }
 DirectStep result{descriptors_.size(),false};
#ifndef NDEBUG
 result.context=hashPath(from);
#endif
 descriptors_.push_back(d);return result;
}
DirectStep DirectTransitions::reuse(const PathState& from,DirectStep step){
 charge(descriptors_[step.descriptor].former!=absent);step.inherited=true;
#ifndef NDEBUG
 step.context=hashPath(from);
#endif
 return step; // Immutable stable index: no descriptor/closed-segment append.
}
PathState DirectTransitions::apply(const PathState& from,DirectStep step,HistoryPool& histories)const{
 assert(step.context==hashPath(from));
 assert(validOwnerForOracle(histories));
 const auto& d=descriptors_[step.descriptor];auto result=from;
 if(d.former!=absent){
  if(step.inherited){
   // Copy by value before append: its node vector may grow or rehash.
   auto former=histories.closedSegment(d.former);
   const auto length=from.last.length+former.length-d.prototype_length;
   auto following=former.following;
   if(following.code==-2){following.left=from.last.following.left;following.right=from.last.following.right;}
   former=from.last;former.length=length;former.following=following;
   result.history=histories.append(from.history,former);
  }else{
   // join already interned this exact parent/segment. A repeated append would
   // return before capacity/allocation checks (HistoryPool::append hit path).
   assert(histories.parentOf(d.former)==from.history);
   result.history=d.former;
  }
  ++result.blocks;result.last=d.last;
 }else if(step.inherited){
  result.last=from.last;result.last.length=from.last.length+d.last.length-d.prototype_length;
  result.last.mate=d.last.mate;result.last.junction=d.last.junction;
  result.last.following.annotation=0;result.last.following.strand=0;
 }else result.last=d.last;
 result.last_seed=d.target_seed;result.read_end=d.read_end;result.genome_end=d.genome_end;
 result.score+=d.score;accumulate(result.counts,d.added);return result;
}
}
