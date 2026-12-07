#include "krinon_compact.hpp"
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
CompactStep CompactTransitions::record(const PathState& from,const PathState& to,const HistoryPool& histories){
 charge(from.blocks!=to.blocks);
 CompactTransition d{to.last,difference(to.counts,from.counts),absent,from.last.length,to.read_end,to.genome_end,to.last_seed,to.score-from.score};
 if(from.blocks!=to.blocks){std::array<Segment,block_capacity> parts;histories.unpack(to,parts);d.former=former_.size();former_.push_back(parts[to.blocks-2]);}
 CompactStep result{descriptors_.size(),false};
#ifndef NDEBUG
 result.context=hashPath(from);
#endif
 descriptors_.push_back(d);return result;
}
CompactStep CompactTransitions::reuse(const PathState& from,CompactStep step){
 charge(descriptors_[step.descriptor].former!=absent);step.inherited=true;
#ifndef NDEBUG
 step.context=hashPath(from);
#endif
 return step; // Immutable stable index: no descriptor/closed-segment append.
}
PathState CompactTransitions::apply(const PathState& from,CompactStep step,HistoryPool& histories)const{
 assert(step.context==hashPath(from));
 const auto& d=descriptors_[step.descriptor];auto result=from;
 if(d.former!=absent){
  auto former=former_[d.former];
  if(step.inherited){
   const auto length=from.last.length+former.length-d.prototype_length;
   auto following=former.following;
   if(following.code==-2){following.left=from.last.following.left;following.right=from.last.following.right;}
   former=from.last;former.length=length;former.following=following;
  }
  result.history=histories.append(from.history,former);++result.blocks;result.last=d.last;
 }else if(step.inherited){
  result.last=from.last;result.last.length=from.last.length+d.last.length-d.prototype_length;
  result.last.mate=d.last.mate;result.last.junction=d.last.junction;
  result.last.following.annotation=0;result.last.following.strand=0;
 }else result.last=d.last;
 result.last_seed=d.target_seed;result.read_end=d.read_end;result.genome_end=d.genome_end;
 result.score+=d.score;accumulate(result.counts,d.added);return result;
}
}
