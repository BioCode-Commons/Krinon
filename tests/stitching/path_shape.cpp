// Internal implementation visibility is confined to this independent oracle TU.
#include "../../stitching/krinon_stitch.cpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../runtime/defaults.hpp"
#include <thread>
#include <sstream>
#include <atomic>
#include <stdexcept>
using namespace krinon::star2711b;
using namespace krinon::star2711b::krinon_stitch;
namespace {
void need(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
void primitive(unsigned count){
 ShapeObserver o;o.beginRead();o.beginWindow(3,1);
 std::vector<PathState> states;
 std::unordered_multimap<unsigned,PathState> buckets;
 unsigned expected_merged=0;
 for(unsigned i=0;i<count*2;++i){PathState p;p.last_seed=2;p.read_end=30;p.genome_end=80;p.history=(i%count)/3;p.counts.mismatches=(i%count)%3;p.last.length=10+(i%count)/7;
  // Deliberately one hash for all states: complete equality is the only merge.
  bool equal=false;for(const auto& [hash,v]:buckets)if(v==p){equal=true;break;}
  if(equal){o.duplicate();++expected_merged;}else {buckets.emplace(0,p);states.push_back(p);o.newState(2);}
 }
 o.process(0);o.process(1);o.process(2);ShapeWork w;w.build_ns=10;w.search_ns=20;w.finish_ns=30;w.solve_ns=60;o.endWindow(w,true);o.endRead({1,2,63},false,false);
 const auto group=count<=8?1:count<=16?2:3;
 need(!o.totals.invalid&&o.endpoint[2]==count&&o.totals.groups[group].maximum_endpoint_states==count&&o.totals.groups[group].distinct==count&&o.totals.groups[group].merged==expected_merged,"8/9/hash/full-state distinct oracle");need((o.totals.affected_reads!=0)==(count>8),"read overflow boundary");
 need(o.totals.groups[group].work.search_ns==20&&o.totals.groups[group].work.finish_ns==30,"exclusive phase oracle");
}
std::string snapshot(const CandidateSet& set){std::ostringstream s;s<<set.generation.value<<':'<<set.markers.legacy_map_marker<<':'<<set.markers.normal_early_stop<<':'<<(set.best?set.best->value:UINT64_MAX)<<':'<<set.markers.diagnostics.size();for(const auto& w:set.windows){s<<'W'<<w.window.value;for(auto id:w.ordered)s<<','<<id.value;}for(const auto& c:set.candidates){s<<'C'<<c.id.value<<','<<c.window.value<<','<<c.chromosome.value<<','<<int(c.orientation)<<','<<int(c.original_read_orientation)<<','<<(c.single_mate?int(*c.single_mate):-1)<<','<<c.read_start.value<<','<<c.original_read_start.value<<','<<c.read_length<<','<<c.genome_start.value<<','<<c.genome_length<<','<<c.chromosome_start;const auto& m=c.metrics;s<<'M'<<m.score<<','<<m.matches<<','<<m.mismatches<<','<<m.mapped_length<<','<<m.extension_length<<','<<m.gap_count<<','<<m.gap_bases<<','<<m.deletion_count<<','<<m.deletion_bases<<','<<m.insertion_count<<','<<m.insertion_bases<<','<<m.unique_seeds<<','<<m.anchor_seeds<<','<<m.intron_motif_counts[0]<<','<<m.intron_motif_counts[1]<<','<<m.intron_motif_counts[2]<<','<<int(m.motif_strand)<<','<<m.has_splice;for(const auto& b:c.blocks)s<<'B'<<b.read_start.value<<','<<b.genome_start.value<<','<<b.length<<','<<int(b.mate)<<','<<(b.sjdb?b.sjdb->value:UINT64_MAX);for(const auto& b:c.boundaries)s<<'J'<<int(b.kind)<<','<<int(b.motif)<<','<<int(b.annotation)<<','<<int(b.strand)<<','<<b.shift_left<<','<<b.shift_right;}return s.str();}
void graphOracle(unsigned n,bool anchor,unsigned length){
 auto bases=std::make_shared<std::vector<BaseCode>>(2048,BaseCode::A);auto storage=std::make_shared<GenomeStorage>();storage->metadata={{{ChromosomeId{0},"shape",GenomeOffset{0},bases->size()}},GenomeOffset{bases->size()},"shape-fixture"};storage->sequence_storage=bases;storage->forward=*bases;GenomeReferenceData ref(storage,{}, {},0);
 auto prepared=prepareSingleFastq("@shape",std::string(length,'A'),std::string(length,'I'),3);auto read=prepared.mapping.view();AlignmentWindow window{};window.alive=true;window.id=WindowId{0};
 for(unsigned i=0;i<n;++i)window.seeds.push_back({ReadOffset{2+i*4},GenomeOffset{102+i*4},2,1,true,MateId::First,{}});if(anchor)window.last_anchor=n/2;
 Settings settings{defaultStarSingleStitchConfig().common,defaultStarScoreConfig()};
 GraphWorkspace ws("shape",settings,"krinon-single-stitch-v1",true);ws.preallocate({8ULL*1024*1024,128});WindowBatch batch{};batch.windows.push_back(window);CandidateSet a,b;auto status=run(read,batch,ref.view(),ref,ws,a);need(!std::holds_alternative<Failure>(status),"off failure");auto mates=ws.mate_scores;
 ShapeObserver observed;observed.beginRead();{ShapeScope scope(observed);status=run(read,batch,ref.view(),ref,ws,b);}observed.endRead({0,0,1000000000},false,false);need(!std::holds_alternative<Failure>(status)&&snapshot(a)==snapshot(b)&&mates==ws.mate_scores&&!observed.totals.invalid,"on/off candidates/mate_scores/markers");
 if(n>2){
  // Independent DAG: explicit full-state equality vectors, no graph edges,
  // hash table, state witness, or production record function.
  HistoryPool hp;hp.reset();ExtensionCache ex;ex.reset();TransitionCache tc;tc.reset();TransitionEngine e(ref,read,window,settings,hp,ex,tc);std::vector<std::vector<PathState>> at(n);
  for(unsigned i=0;i<n;++i){at[i].push_back(initialPath(window,i));if(window.last_anchor==i)break;}
  std::uint64_t distinct=0,merged=0;
  for(unsigned i=0;i<n;++i){need(observed.endpoint[i]==at[i].size(),"process endpoint not complete or distinct wrong");distinct+=at[i].size();for(const auto& p:at[i])for(unsigned j=i+1;j<n;++j){if(window.last_anchor&&j>*window.last_anchor&&p.counts.anchors==0)continue;PathState next;if(!e.join(p,j,geometry(window.seeds[i],window.seeds[j]),next))continue;auto& target=at[j];if(std::find(target.begin(),target.end(),next)==target.end())target.push_back(next);else ++merged;}}
  std::uint64_t actual=0,merges=0;for(auto& g:observed.totals.groups){actual+=g.distinct;merges+=g.merged;}need(actual==distinct&&merges==merged,"DAG enumeration distinct/merged");
 }
 // Reuse workspace and observer across reads, including multiple windows.
 batch.windows.push_back(window);observed.beginRead();{ShapeScope scope(observed);status=run(read,batch,ref.view(),ref,ws,b);}observed.endRead({0,0,1000000000},false,false);need(!observed.totals.invalid&&observed.totals.reads==2,"multiwindow reuse");
 if(n==7&&!anchor){auto huge=window;huge.seeds.resize(12000,window.seeds[0]);TransitionEngine capengine(ref,read,huge,settings,ws.histories,ws.extensions,ws.transitions);ShapeObserver cap;cap.beginRead();bool failed=false;{ShapeScope scope(cap);try{ws.solve(capengine);}catch(const WorkspaceCapacity&){failed=true;}}cap.endRead({},failed,false);need(failed&&cap.totals.failed_windows==1,"actual Capacity failure observation");}

}
}
int main(){try{
 for(unsigned n:{1u,2u,8u,9u,16u,17u})primitive(n);
 for(unsigned n=1;n<=7;++n)for(bool anchor:{false,true})graphOracle(n,anchor,100);
 for(unsigned length:{255u,256u,650u,651u,900u})graphOracle(5,false,length);
 ShapeObserver a,b;a.beginRead();a.beginWindow(1,-1);ShapeWork w;{ShapeScope scope(a);need(activePathShape()==&a,"TLS install");{ShapeScope inner(b);need(activePathShape()==&b,"nested TLS");}need(activePathShape()==&a,"TLS restore");}a.endWindow(w,false);a.endRead({},true,false);need(a.totals.failed_windows==1&&a.totals.failed_reads==1&&activePathShape()==nullptr,"failure scope");
 ShapeObserver invalid;invalid.beginWindow(3,-1);invalid.process(0);invalid.newState(0);need(invalid.totals.invalid,"back-edge must fail");
 std::atomic<unsigned> passed=0;std::vector<std::thread> workers;for(unsigned i=0;i<32;++i)workers.emplace_back([&,i]{try{ShapeObserver o;ShapeScope scope(o);for(unsigned k=0;k<20;++k){primitive(i%2?8:9);need(activePathShape()==&o,"thread-local isolation");}++passed;}catch(...){}});for(auto& t:workers)t.join();need(passed==32,"32 worker oracle");
 need(sizeof(ShapeObserver)*32+65536<16*1024*1024,"fixed observation budget");std::cout<<"shape oracle: exact 8/9/hash collisions/history/count/tail, independent DAG, on/off metadata, long reads, scopes/failure, 32threads PASS\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
