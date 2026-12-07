#include "../../stitching/krinon_compact_direct.hpp"
#include "../../stitching/krinon_compact.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../runtime/defaults.hpp"
#include <iostream>
#include <stdexcept>
using namespace krinon::star2711b;
using namespace krinon::star2711b::krinon_stitch;
namespace {
void need(bool x,const char* m){if(!x)throw std::runtime_error(m);}
template<class T>T take(Result<T> x){if(auto* f=std::get_if<Failure>(&x))throw std::runtime_error(f->message);return std::get<T>(std::move(x));}
PathState copyPath(const PathState& p,const HistoryPool& source,HistoryPool& destination){
 std::array<Segment,block_capacity> parts;source.unpack(p,parts);auto q=p;q.history=absent;
 for(unsigned i=0;i+1<p.blocks;++i)q.history=destination.append(q.history,parts[i]);return q;
}
bool equalPath(PathState a,const HistoryPool& ap,PathState b,const HistoryPool& bp){
 std::array<Segment,block_capacity> x,y;ap.unpack(a,x);bp.unpack(b,y);const auto blocks=a.blocks;
 a.history=b.history=absent;return a==b&&std::equal(x.begin(),x.begin()+blocks,y.begin());
}
void local(){
 std::uint64_t cases=0,reuses=0;
 for(unsigned blocks:{1u,2u,19u})for(bool opens:{false,true})for(int code:{-2,-1,0,1,6}){
  HistoryPool oldh,newh;oldh.reset();newh.reset();
  Segment dummy{1,2,3};newh.append(absent,dummy); // Deliberately different pool IDs.
  PathState a{};a.last={100,500,20,7,0,{9,4,3,11,13}};a.first_read=90;a.first_genome=490;a.read_end=119;a.genome_end=519;a.blocks=blocks;a.last_seed=0;a.score=31;
  a.counts={31,2,3,9,4,12,5,15,6,7};
  for(unsigned i=1;i<blocks;++i){Segment p{std::uint64_t(i),std::uint64_t(400+i),1,absent,0,{1,1,1,i,i+1}};a.history=oldh.append(a.history,p);}
  auto b=a;b.score+=17;b.counts.matches-=3;b.counts.mismatches+=2;b.counts.unique+=1;b.counts.anchors+=2;b.last_seed=1;b.read_end=145;b.genome_end=555;
  if(opens){auto former=a.last;former.length+=3;former.following={code,1,2,17,19};b.history=oldh.append(a.history,former);++b.blocks;b.last={125,535,21,9,0,{4,2,1,21,23}};}
  else{b.last.length+=26;b.last.junction=9;b.last.following={code,2,1,21,23};}
  auto na=copyPath(a,oldh,newh),nb=copyPath(b,oldh,newh);
  StitchGraph graph;CompactTransitions compact;WindowSeed target{{125},{535},21,1,true,MateId::First,{}};
  const auto edge=graph.seed(a);compact.seed(na);const auto oldstep=graph.record(a,b,edge,target,oldh);const auto step=compact.record(na,nb,newh);
  DirectTransitions direct;direct.seed(na);const auto ds=direct.record(na,nb,newh);need(direct.apply(na,ds,newh)==compact.apply(na,step,newh),"direct prototype versus25 complete state");
  need(equalPath(graph.follow(a,oldstep,oldh),oldh,compact.apply(na,step,newh),newh),"prototype complete fields/history");
  need(equalPath(b,oldh,compact.apply(na,step,newh),newh),"prototype direct independent state");
  for(int delta:{-10,0,12}){
   auto from=a;from.last.length+=delta;from.last.read-=delta;from.last.genome-=delta;
   from.last.junction=101;from.last.mate=1;from.last.following={8,7,6,101,103};
   from.first_read=from.last.read;from.first_genome=from.last.genome;from.score=93;from.counts={99,5,6,18,7,21,8,24,9,10};
   if(blocks>1){Segment prefix{8,9,1,22,1,{2,3,1,4,5}};from.history=absent;for(unsigned i=1;i<blocks;++i)from.history=oldh.append(from.history,prefix);}
   auto nfrom=copyPath(from,oldh,newh);const auto pred=graph.seed(from);compact.seed(nfrom);direct.seed(nfrom);
   const auto rebased=graph.rebase(from,a.last.length,oldstep,pred);const auto saved=compact.stored(),closed=compact.closed();const auto applied=compact.reuse(nfrom,step);const auto da=direct.reuse(nfrom,ds);const auto dstored=direct.stored();
   need(compact.stored()==saved&&compact.closed()==closed,"reuse must not append descriptor/former");
   const auto expected=graph.follow(from,rebased,oldh),got=compact.apply(nfrom,applied,newh);need(direct.apply(nfrom,da,newh)==got&&direct.stored()==dstored,"direct inherited versus25 state/no append");
   need(equalPath(expected,oldh,got,newh),"rebased complete fields including equal length metadata");
   const auto before=newh.used();need(compact.apply(nfrom,applied,newh).history==got.history&&newh.used()==before,"canonical history dedup within own pool");
   // Initial same-end reuse may itself become the next cached prototype.
   auto next=from;next.last.length+=2;next.last.read-=2;next.last.genome-=2;next.last.following.left=991;next.last.following.right=993;
   auto nnext=copyPath(next,oldh,newh);const auto ep=graph.seed(next);compact.seed(nnext);direct.seed(nnext);auto r2=graph.rebase(next,from.last.length,rebased,ep);auto c2=compact.reuse(nnext,applied);auto d2=direct.reuse(nnext,da);need(direct.apply(nnext,d2,newh)==compact.apply(nnext,c2,newh),"direct chained same-end versus25");
   need(equalPath(graph.follow(next,r2,oldh),oldh,compact.apply(nnext,c2,newh),newh),"chained same-end reuse shares immutable descriptor");
   need(compact.stored()==saved&&compact.closed()==closed&&compact.logicalEdges()==graph.exons.size()+graph.connectors.size(),"storage unchanged and legacy logical capacity count exact");++reuses;
  }++cases;
 }
 for(std::uint64_t read:{10ULL,1023ULL,1024ULL,2048ULL})for(std::uint64_t genome:{50ULL,(1ULL<<52)-1,(1ULL<<52)+7}){
  StitchGraph g;CompactTransitions c;PathState a{};a.blocks=1;a.last={read,genome,4};a.read_end=read+3;a.genome_end=genome+3;auto b=a;b.last.length=2;b.last.read+=2;b.last.genome+=2;auto x=g.seed(a),y=g.seed(b);c.seed(a);c.seed(b);
  need((g.exons[x].to==g.exons[y].to)==(a.read_end==b.read_end&&a.genome_end==b.genome_end),"full coordinate same-end including overflow ports");
 }
 for(bool overflow:{false,true}){
  StitchGraph g;CompactTransitions c;g.preallocate(2,1);c.preallocate(2,1);PathState a{};a.blocks=1;a.last={overflow?1024ULL:0ULL,overflow?(1ULL<<52):0ULL,1};a.read_end=a.last.read;a.genome_end=a.last.genome;
  g.seed(a);c.seed(a);auto b=a;b.last.read+=2;b.read_end+=2;
  bool gf=false,cf=false;try{g.seed(b);}catch(const WorkspaceCapacity&){gf=true;}try{c.seed(b);}catch(const WorkspaceCapacity&){cf=true;}need(gf==cf,"overflow coordinate capacity exactly legacy");
  if(!overflow){try{g.seed(a);}catch(const WorkspaceCapacity&){gf=true;}try{c.seed(a);}catch(const WorkspaceCapacity&){cf=true;}need(gf&&cf,"logical exon capacity preserved");}
  g.reset();c.reset();g.seed(a);c.seed(a);need(c.logicalEdges()==1&&g.exons.size()==1,"capacity failure reset reuse");
 }
 std::cout<<"compact local prototypes="<<cases<<" reuse_cases="<<reuses<<" independent pools/history/metadata/insertion/modular counts/overflow/capacity passed\n";
}
void borrowedLifetime(){
 HistoryPool pool,other;pool.reset();other.reset();DirectTransitions direct;CompactTransitions old;
 PathState a{};a.blocks=1;a.last={10,100,10,absent,0,{-2,0,0,7,9}};a.read_end=19;a.genome_end=109;
 auto b=a;auto former=a.last;former.length=12;former.following={-2,1,2,15,17};b.history=pool.append(a.history,former);b.blocks=2;b.last={22,112,5};b.read_end=26;b.genome_end=116;
 auto step=direct.record(a,b,pool);auto prior=old.record(a,b,pool);auto initial_capacity=pool.capacitiesForOracle();
 // Unfrozen pool: force both node relocation and hash-table rehash after record.
 for(unsigned i=0;i<5000;++i)pool.append(absent,Segment{10000+i,20000+i,1});
 need(pool.capacitiesForOracle()[0]>initial_capacity[0]&&pool.capacitiesForOracle()[1]>initial_capacity[1],"test must force history growth/rehash");
 need(direct.apply(a,step,pool)==b&&old.apply(a,prior,pool)==b,"borrow prototype survives growth and shared canonical ID");
 while(pool.used()<pool.capacitiesForOracle()[0])pool.append(absent,Segment{30000+pool.used(),40000+pool.used(),1});
 auto from=a;from.last.length+=3;from.last.following.left=177;from.last.following.right=199;
 const auto ds=direct.reuse(from,step);const auto os=old.reuse(from,prior);auto cap=pool.capacitiesForOracle();auto result=direct.apply(from,ds,pool);
 need(pool.capacitiesForOracle()[0]>cap[0]&&pool.capacitiesForOracle()[1]>cap[1],"inherited apply must itself grow and rehash after local copy");
 need(result==old.apply(from,os,pool),"borrow inherited exact25 state across append relocation");
#ifndef NDEBUG
 need(direct.validOwnerForOracle(pool)&&!direct.validOwnerForOracle(other),"borrowed raw ID cannot cross pool");
#endif
 direct.reset();pool.reset();
#ifndef NDEBUG
 need(!direct.validOwnerForOracle(pool),"reset invalidates owner before pool generation");
#endif
 need(direct.stored()==0,"descriptor reset precedes reuse of old numerical history IDs");
 b.history=pool.append(absent,former);auto again=direct.record(a,b,pool);need(direct.apply(a,again,pool)==b,"next window new borrow epoch");
 HistoryPool limited;limited.preallocate(1);limited.reset();DirectTransitions bounded;CompactTransitions oldbounded;b.history=limited.append(absent,former);auto bd=bounded.record(a,b,limited);auto bo=oldbounded.record(a,b,limited);
 need(bounded.apply(a,bd,limited)==oldbounded.apply(a,bo,limited)&&limited.used()==1,"prototype at full pool must preserve old hit-before-capacity behavior");
 bool nf=false,of=false;try{bounded.apply(from,bounded.reuse(from,bd),limited);}catch(const WorkspaceCapacity&){nf=true;}try{oldbounded.apply(from,oldbounded.reuse(from,bo),limited);}catch(const WorkspaceCapacity&){of=true;}need(nf&&of,"inherited capacity failures unchanged");
 bounded.reset();limited.reset();b.history=limited.append(absent,former);bd=bounded.record(a,b,limited);need(bounded.apply(a,bd,limited)==b,"capacity failure reset recovery");
 std::cout<<"direct borrow growth/rehash within inherited apply, own-pool IDs, prototype full-capacity hit, reset/exception recovery passed\n";
}
void budgets(){
 for(std::size_t n=1024;n<=1048576;n*=2){need(compactSingleWorkspaceBytes(n)<=legacySingleWorkspaceBytes(n),"compact must not exceed legacy preallocation at fixed logical n");need(compactDirectSingleWorkspaceBytes(n)<=compactSingleWorkspaceBytes(n),"direct must not exceed25 at same n");}
 std::cout<<"compact sizes descriptor="<<sizeof(CompactTransition)<<" former="<<sizeof(Segment)<<" step="<<sizeof(CompactStep)<<" old_exon="<<sizeof(ExonEdge)<<" old_connector="<<sizeof(ConnectorEdge)<<" old_step="<<sizeof(GraphStep)<<" old_n1024="<<legacySingleWorkspaceBytes(1024)<<" compact_n1024="<<compactSingleWorkspaceBytes(1024)<<'\n';
}
}
int main(){try{local();borrowedLifetime();budgets();}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
