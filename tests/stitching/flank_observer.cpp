#define main original_anchor_pair_test_main
#include "../pipeline/anchor_pair.cpp"
#undef main
#include "../../stitching/flank_observer.hpp"
#include "../../stitching/krinon_match_run.hpp"
#include "../../pipeline/single_end/pipeline.hpp"
#include <tuple>
namespace {
using namespace krinon_stitch;
bool eq(const Extension& a,const Extension& b){return std::tie(a.length,a.matches,a.mismatches,a.score,a.performed)==std::tie(b.length,b.matches,b.mismatches,b.score,b.performed);}
struct Direct {Extension result;std::uint64_t k=0;unsigned stop=0;};
Direct scalar(std::span<const BaseCode> q,std::span<const BaseCode> g,const ExtensionKey& key,std::uint64_t maximum,double fraction){
 Direct d;int score=0;std::uint64_t good=0,bad=0;int traversed=0;
 for(;traversed<int(key.length);++traversed){auto gi=key.genome+key.step*traversed;
  if(gi==absent||g[gi]==BaseCode::GenomePadding){d.stop=1;if(key.forced)d.result={0,0,maximum+1,-999999999,true};break;}
  auto qi=key.read+key.step*traversed;auto base=q[qi];++d.k;
  if(base==BaseCode::MateSpacer){d.stop=2;break;}
  if(unsigned(base)>3||unsigned(g[gi])>3)continue;
  if(base==g[gi]){++good;++score;if(!key.forced&&score>d.result.score&&bad+key.previous_mismatches<=std::min(fraction*double(key.previous_length+traversed+1),double(maximum)))d.result={std::uint64_t(traversed+1),good,bad,score,true};}
  else{if(!key.forced&&bad+key.previous_mismatches>=std::min(fraction*double(key.previous_length+key.length),double(maximum))){d.stop=3;break;}++bad;--score;}
 }
 if(key.forced&&!d.result.performed&&traversed>0)d.result={std::uint64_t(traversed),good,bad,score,true};return d;
}
void observerOracle(const Fixture& f){
 auto prepared=prepareSingleFastq("@flank",std::string(64,'A'),std::string(64,'I'),0);auto read=prepared.mapping.view();read.budget.mismatch_limit=20;
 AlignmentWindow window{};Settings settings{defaultStarStitchCommonConfig(),defaultStarScoreConfig()};auto histories=std::make_unique<HistoryPool>();auto cache=std::make_unique<ExtensionCache>();auto transitions=std::make_unique<TransitionCache>();TransitionEngine engine(*f.ref,read,window,settings,*histories,*cache,*transitions);
 std::vector<BaseCode> q(64,BaseCode::A),g(4096,BaseCode::A);engine.sequence=q;engine.genome=g;g[110]=BaseCode::C;auto observer=std::make_unique<FlankObserver>();
 std::uint64_t reference_k=0;
 const auto call=[&](ExtensionKey key,bool hit=false){auto expected=scalar(q,g,key,20,.3);const auto before=observer->window;auto result=engine.extend(key);require(eq(result,expected.result),"production scalar extension differs independent direct loop");if(!hit){reference_k+=expected.k;require(observer->window.scan_positions-before.scan_positions==expected.k,"actual scanned prefix count");require(observer->window.misses==before.misses+1,"miss accounted");}else require(observer->window.hits==before.hits+1&&observer->window.scan_positions==before.scan_positions,"exact hit has no timer/positions");return expected;};
 {
  FlankScope scope(*observer);FlankWindowScope ws(engine,true);FlankFinishScope finish;cache->reset();
  ExtensionKey key{0,100,32,64,20,1,false};auto short_scan=call(key);require(short_scan.k==11&&short_scan.stop==3,"budget short prefix fixture");call(key,true);
  key.previous_mismatches=0;call(key);require(observer->window.bucket[PartialNew].calls==1&&observer->window.D_ns==0,"partial overlap never D");
  key.previous_length=63;call(key);require(observer->window.bucket[FullDifferent].calls==1,"length context repeated long prefix");
  key.previous_mismatches=20;call(key);require(observer->window.bucket[FullDifferent].calls==2,"long then short fully covered context");
  cache->reset();key.previous_length=64;call(key);require(observer->window.bucket[FullSame].calls==1,"same first context cache reset is not budget opportunity");
  for(auto k:{ExtensionKey{1,100,32,64,0,1,false},ExtensionKey{0,101,32,64,0,1,false},ExtensionKey{0,100,31,64,0,1,false},ExtensionKey{31,131,32,64,0,-1,false},ExtensionKey{0,100,32,64,0,1,true}})call(k);
  require(observer->window.bucket[First].calls==6,"physical key dimensions remain distinct");require(observer->window.scan_positions==observer->window.key_max_positions+observer->window.overlap_positions,"sum(k)-max exact overlap");ws.complete();
 }
 require(!activeFlank()&&!observer->in_window&&!observer->sequence_identity&&!observer->genome_identity,"window/read scope cleans borrowed identity");require(observer->totals.scan_positions==reference_k,"total real positions");
 {
  // Each changed synthetic sequence/reference has its own immutable window scope.
  const auto before=observer->totals;
  const auto one=[&](ExtensionKey key,unsigned kind){
   g.assign(4096,BaseCode::A);q.assign(64,BaseCode::A);
   if(kind==1)g[101]=BaseCode::GenomePadding;if(kind==2)q[0]=BaseCode::MateSpacer;if(kind==3)q[0]=BaseCode::N;if(kind==4)g[104]=BaseCode::C;
   engine.sequence=q;engine.genome=g;FlankScope scope(*observer);FlankWindowScope ws(engine,true);FlankFinishScope finish;cache->reset();auto expected=call(key);if(kind==4)require(expected.k==1&&expected.stop==3,"immediate budget scans one actual pair");require(observer->window.D_ns==0,"zero/short/sentinel generation no D");ws.complete();
  };
  one({0,100,0,64,0,1,false},0);one({0,100,1,64,0,1,false},0);one({0,101,9,64,0,1,true},1);one({0,102,9,64,0,1,false},2);one({0,103,9,64,0,1,false},3);one({0,104,9,64,20,1,false},4);one({0,absent,9,64,0,-1,false},0);one({63,200,1,64,0,1,false},0);
  require(observer->totals.zero_requested-before.zero_requested==1&&observer->totals.padding_stop-before.padding_stop==2&&observer->totals.spacer_stop-before.spacer_stop==1&&observer->totals.budget_stop-before.budget_stop==1,"stop causes explicit");
 }
 {
  FlankScope scope(*observer);FlankWindowScope ws(engine,true);FlankFinishScope finish;cache->reset();
  for(unsigned i=0;i<257;++i)call({0,200+8*i,8,64,0,1,false});
  require(observer->window.overflow==1&&observer->window.collisions>0,"256 slots full collision and explicit overflow");require(observer->window.D_ns==0,"overflow cannot manufacture D");ws.complete();
 }
 auto oldfailed=observer->totals.failed_windows;
 try{FlankScope scope(*observer);FlankWindowScope ws(engine,true);FlankFinishScope finish;throw std::runtime_error("fixed scope exception");}catch(const std::runtime_error&){}
 require(observer->totals.failed_windows==oldfailed+1&&!activeFlank()&&!observer->in_window,"exception scope restored");
 {FlankScope scope(*observer);FlankWindowScope ws(engine,true);FlankFinishScope finish;cache->reset();call({0,200,8,64,0,1,false});require(observer->window.bucket[First].calls==1,"read/window reset forgets old key prefix");ws.complete();}
 {FlankScope scope(*observer);FlankWindowScope ws(engine,false);FlankFinishScope finish;engine.extend({0,200,9,64,0,1,false});ws.complete();}
 require(observer->totals.unsupported==1&&observer->totals.invalid==0,"unsupported not mixed into gains");require(observer->totals.D_ns==observer->totals.bucket[FullDifferent].ns,"D ownership identity");observer->totals.write(std::cout);std::cout<<"\nflank observer production scalar oracle passed\n";
}
std::string effectsText(const FragmentEffects& e){
 std::ostringstream s;s<<samText(checked(encodeSam(e.fragment,e.output)).sam);
 s<<"J"<<e.junctions.fragment.file_group<<','<<e.junctions.fragment.ordinal;for(const auto& j:e.junctions.ordered)s<<';'<<j.key.start.value<<','<<j.key.gap<<','<<int(j.strand)<<','<<int(j.motif)<<','<<int(j.annotation)<<','<<j.overhang<<','<<j.unique_fragment;
 const auto& x=e.statistics;s<<"T"<<x.reads<<','<<x.read_bases<<','<<x.mapped_unique<<','<<x.mapped_multiple<<','<<x.mapped_bases<<','<<x.mismatches<<','<<x.insertion_count<<','<<x.deletion_count<<','<<x.insertion_bases<<','<<x.deletion_bases<<','<<x.mapped_portion<<','<<x.annotated_splices<<','<<x.unmapped_other<<','<<x.unmapped_short<<','<<x.unmapped_mismatch<<','<<x.unmapped_multi<<','<<x.unmapped_all;for(auto v:x.splices_by_motif)s<<','<<v;
 s<<"D"<<e.output.disposition.mate_mapped[0]<<e.output.disposition.mate_mapped[1]<<','<<e.output.disposition.legacy_unmap_type_after_output<<','<<e.output.disposition.count_as_unmapped_all;for(const auto& u:e.output.unmapped)s<<"U"<<int(u.mate)<<':'<<u.encoded_record;for(const auto& q:e.quality.by_mate){s<<"Q";for(const auto& v:q)s<<int(v.value)<<','<<v.count<<';';}return s.str();
}
void normalPipelineOracle(const Fixture& f){
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::BackendNative,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});auto seed=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<KrinonSeedSearch>(f.index,f.ref,f.ext,plan->compatibility_policy),"krinon-seed-v1");auto window=checked(makeKrinonWindowBuilder(f.ref));auto stitch=checked(makeKrinonSingleStitcher(f.ref));const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);const SingleCandidateMappingConfig cfg{{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0},defaultStarSingleStitchConfig(),defaultStarScoreConfig(),{650,1024,20,10000,255}};auto mapper=checked(makeAnchorPairMapper(f.ref,seed,window,stitch,cfg,defaultStarSelectionConfig(),true));
 const SinglePipelineConfig pc{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),cfg.stitch,cfg.limits};auto pipeline=checked(composeSinglePipeline(f.ref,{mapper,makeStarAlignmentSelector(),makeStarSingleSamProjector()},pc));auto a=checked(pipeline->createWorkspace({UINT64_MAX,128})),b=checked(pipeline->createWorkspace({UINT64_MAX,128}));auto observer=std::make_unique<FlankObserver>();
 std::vector<std::string> queries{f.text.substr(700,90),mutate(f.text.substr(700,90),{60}),f.negative,std::string(60,'N'),f.text.substr(700,20)+f.text.substr(730,30),f.text.substr(700,90)};
 for(unsigned i=0;i<queries.size();++i){const auto& q=queries[i];auto one=prepareSingleFastq("@same",q,std::string(q.size(),'I'),i),two=prepareSingleFastq("@same",q,std::string(q.size(),'I'),i);LegacyRandomState r1{std::mt19937(8),{}},r2=r1;auto off=checked(pipeline->computeSingle(std::move(one),*a,r1));FragmentEffects on;{FlankScope scope(*observer);on=checked(pipeline->computeSingle(std::move(two),*b,r2));}require(effectsText(off)==effectsText(on)&&r1.engine==r2.engine,"normal observed/unobserved complete effects/RNG");require(!observer->in_window&&!activeFlank(),"normal mapper resets all scopes");}
 auto failwindow=std::make_shared<EvidenceWindowBuilder>(window);auto failmapper=checked(makeAnchorPairMapper(f.ref,seed,failwindow,stitch,cfg,defaultStarSelectionConfig(),true));auto fp=checked(composeSinglePipeline(f.ref,{failmapper,makeStarAlignmentSelector(),makeStarSingleSamProjector()},pc));auto fw=checked(fp->createWorkspace({UINT64_MAX,128}));
 LegacyRandomState frng{std::mt19937(9),{}};{FlankScope scope(*observer);auto bad=prepareSingleFastq("@failure",f.negative,std::string(f.negative.size(),'I'),777777);auto failed=fp->computeSingle(std::move(bad),*fw,frng);require(std::holds_alternative<Failure>(failed),"production mapper injected Failure preserved");}
 require(!observer->in_window&&!activeFlank(),"Failure observer scope clean");
 auto recoveredRead=prepareSingleFastq("@recovered",f.negative,std::string(f.negative.size(),'I'),777778),baselineRead=prepareSingleFastq("@recovered",f.negative,std::string(f.negative.size(),'I'),777778);LegacyRandomState rr{std::mt19937(9),{}},br=rr;FragmentEffects recovered;{FlankScope scope(*observer);recovered=checked(fp->computeSingle(std::move(recoveredRead),*fw,rr));}auto baseline=checked(fp->computeSingle(std::move(baselineRead),*fw,br));require(effectsText(recovered)==effectsText(baseline)&&rr.engine==br.engine,"Failure next-read complete effects/RNG reuse");
 require(observer->totals.whole>0&&observer->totals.pair>0&&observer->totals.regular>0,"true normal17/21/regular retained");std::cout<<"normal observed/unobserved complete effects/RNG paths passed\n";
}
}
int main(){try{setenv("KRINON_MATCH_RUN","scalar",1);okay(krinon_stitch::match_run::initialize());auto f=build(std::filesystem::temp_directory_path()/"krinon-flank-observer");observerOracle(f);normalPipelineOracle(f);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
