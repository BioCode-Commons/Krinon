#include "full_unique.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <tuple>
namespace krinon::star2711b {
namespace {
using Clock=std::chrono::steady_clock;
std::uint64_t ns(Clock::time_point p){return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-p).count();}
Failure error(const MappingRead& r,std::string message){return {ErrorKind::Internal,Stage::Plan,r.fragment,1,std::move(message)};}
// Fixed eligibility policy. Explicit values avoid an algorithm-to-runtime
// dependency; integration tests require agreement with the production defaults.
SeedConfig supportedSeed(){return {50,0,1.0,10000,1000,12,5,10,0};}
ScoreConfig supportedScore(){return {0,-8,-4,-8,-2,-2,-2,-2,1,2,-0.25};}
SelectionConfig supportedSelection(){return {1,10,{},"Old_2.4","OneBestScore"};}
StitchCommonConfig supportedStitch(){return {21,0,5,3,{0,-1,0,0},0,0.66,100,10000,"Local",true,false,"None","RemoveInconsistentStrands","None",0.3,1};}
bool equal(const SeedConfig& a,const SeedConfig& b){return a.seedSearchStartLmax==b.seedSearchStartLmax && a.seedSearchLmax==b.seedSearchLmax && a.seedSearchStartLmaxOverLread==b.seedSearchStartLmaxOverLread && a.seedMultimapNmax==b.seedMultimapNmax && a.seedPerReadNmax==b.seedPerReadNmax && a.seedSplitMin==b.seedSplitMin && a.seedMapMin==b.seedMapMin && a.maxNsplit==b.maxNsplit && a.outFilterMatchNmin==b.outFilterMatchNmin;}
bool equal(const ScoreConfig& a,const ScoreConfig& b){return a.scoreGap==b.scoreGap && a.scoreGapNoncan==b.scoreGapNoncan && a.scoreGapGCAG==b.scoreGapGCAG && a.scoreGapATAC==b.scoreGapATAC && a.scoreDelOpen==b.scoreDelOpen && a.scoreDelBase==b.scoreDelBase && a.scoreInsOpen==b.scoreInsOpen && a.scoreInsBase==b.scoreInsBase && a.scoreStitchSJshift==b.scoreStitchSJshift && a.sjdbScore==b.sjdbScore && a.scoreGenomicLengthLog2scale==b.scoreGenomicLengthLog2scale;}
bool equal(const StitchCommonConfig& a,const StitchCommonConfig& b){return a.alignIntronMin==b.alignIntronMin && a.alignIntronMax==b.alignIntronMax && a.alignSJoverhangMin==b.alignSJoverhangMin && a.alignSJDBoverhangMin==b.alignSJDBoverhangMin && a.alignSJstitchMismatchNmax==b.alignSJstitchMismatchNmax && a.alignSplicedMateMapLmin==b.alignSplicedMateMapLmin && a.alignSplicedMateMapLminOverLmate==b.alignSplicedMateMapLminOverLmate && a.alignTranscriptsPerWindowNmax==b.alignTranscriptsPerWindowNmax && a.alignTranscriptsPerReadNmax==b.alignTranscriptsPerReadNmax && a.alignEndsType==b.alignEndsType && a.alignSoftClipAtReferenceEnds==b.alignSoftClipAtReferenceEnds && a.insertion_flush_right==b.insertion_flush_right && a.outFilterIntronMotifs==b.outFilterIntronMotifs && a.outFilterIntronStrands==b.outFilterIntronStrands && a.outSAMstrandField==b.outSAMstrandField && a.outFilterMismatchNoverLmax==b.outFilterMismatchNoverLmax && a.outFilterMultimapScoreRange==b.outFilterMultimapScoreRange;}
bool equal(const WindowConfig& a,const WindowConfig& b){return a.winAnchorMultimapNmax==b.winAnchorMultimapNmax && a.winBinNbits==b.winBinNbits && a.winBinChrNbits==b.winBinChrNbits && a.winBinN==b.winBinN && a.winAnchorDistNbins==b.winAnchorDistNbins && a.winFlankNbins==b.winFlankNbins && a.seedPerWindowNmax==b.seedPerWindowNmax && a.seedNoneLociPerWindow==b.seedNoneLociPerWindow && a.alignWindowsPerReadNmax==b.alignWindowsPerReadNmax && a.winReadCoverageRelativeMin==b.winReadCoverageRelativeMin && a.winReadCoverageBasesMin==b.winReadCoverageBasesMin;}
bool equal(const CompatibilityLimits& a,const CompatibilityLimits& b){return a.max_combined_read_length==b.max_combined_read_length && a.max_name_length==b.max_name_length && a.max_blocks==b.max_blocks && a.max_multimaps==b.max_multimaps && a.max_sj_repeat_search==b.max_sj_repeat_search;}
bool equal(const SelectionConfig& a,const SelectionConfig& b){return a.outFilterMultimapScoreRange==b.outFilterMultimapScoreRange && a.outFilterMultimapNmax==b.outFilterMultimapNmax && a.outSAMmultNmax==b.outSAMmultNmax && a.outMultimapperOrder==b.outMultimapperOrder && a.outSAMprimaryFlag==b.outSAMprimaryFlag;}
class Workspace final:public StageWorkspace {
 WorkspaceIdentity identity_;
public:
 Workspace(std::string id,std::unique_ptr<StageWorkspace> s,std::unique_ptr<StageWorkspace> w,std::unique_ptr<StageWorkspace> t,bool eligible):identity_{"full-unique-se-shadow-v1",1,std::move(id)},seed(std::move(s)),window(std::move(w)),stitch(std::move(t)),eligible(eligible){single.windows.resize(1);single.windows[0].seeds.reserve(1);}
 const WorkspaceIdentity& identity()const noexcept override{return identity_;}
 void reset()noexcept override{seed->reset();window->reset();stitch->reset();}
 std::unique_ptr<StageWorkspace> seed,window,stitch;
 SeedBatch seeds;WindowBatch windows,single;bool eligible;
};
class Mapper final:public FullUniqueMapper {
 ReferenceLease reference_;const GenomeReferenceData* genome_;
 std::shared_ptr<const ISeedFinder> seed_;std::shared_ptr<const IWindowBuilder> window_;std::shared_ptr<const ISingleStitcher> stitch_;
 SingleCandidateMappingConfig config_;FullUniqueMode mode_;
public:
 Mapper(ReferenceLease r,std::shared_ptr<const ISeedFinder> s,std::shared_ptr<const IWindowBuilder> w,std::shared_ptr<const ISingleStitcher> t,SingleCandidateMappingConfig c,FullUniqueMode mode):reference_(std::move(r)),genome_(dynamic_cast<const GenomeReferenceData*>(reference_.get())),seed_(std::move(s)),window_(std::move(w)),stitch_(std::move(t)),config_(std::move(c)),mode_(mode){}
 std::string_view backendId()const noexcept override{return "full-unique-se-v1";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override {
  const auto view=reference_->view();auto s=seed_->createWorkspace(config_.limits,b);if(auto* e=std::get_if<Failure>(&s))return *e;
  auto w=window_->createWorkspace(config_.window,view,config_.limits,b);if(auto* e=std::get_if<Failure>(&w))return *e;
  auto t=stitch_->createWorkspace(config_.stitch,config_.score,view,config_.limits,b);if(auto* e=std::get_if<Failure>(&t))return *e;
  return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(std::string(view.semantic_id),std::get<std::unique_ptr<StageWorkspace>>(std::move(s)),std::get<std::unique_ptr<StageWorkspace>>(std::move(w)),std::get<std::unique_ptr<StageWorkspace>>(std::move(t)),b.scratch_bytes_max==UINT64_MAX&&b.hit_page_size==128));
 }
 Status mapSingle(const SingleMappingRead& read,StageWorkspace& w,CandidateSet& out)const override {
  CandidateSet unused;FullUniqueAudit audit;
  return mode_==FullUniqueMode::Normal?mapImpl<false,true,false>(read,w,out,unused,audit):mapImpl<false,false,false>(read,w,out,unused,audit);
 }
 Status mapMeasured(const SingleMappingRead& read,StageWorkspace& w,CandidateSet& out,FullUniqueAudit& audit)const override {
  CandidateSet unused;
  return mode_==FullUniqueMode::Normal?mapImpl<true,true,false>(read,w,out,unused,audit):mapImpl<true,false,false>(read,w,out,unused,audit);
 }
 Status mapShadow(const SingleMappingRead& read,StageWorkspace& w,CandidateSet& out,CandidateSet& alternate,FullUniqueAudit& audit)const override{return mapImpl<true,false,true>(read,w,out,alternate,audit);}
 template<bool Measure,bool Early,bool Alternate> Status mapImpl(const SingleMappingRead& typed,StageWorkspace& base,CandidateSet& out,CandidateSet& alternate,FullUniqueAudit& audit)const {
  auto& w=static_cast<Workspace&>(base);const auto& read=typed.view();w.reset();audit={};
  if constexpr(Alternate)alternate={};
  audit.probe.profile=Alternate;audit.probe.stop_on_hit=Early;
  auto at=Measure?Clock::now():Clock::time_point{};Status status;
  if constexpr(Alternate||Early){
   if constexpr(Alternate){const auto guard=Clock::now();const auto enabled=w.eligible;audit.dispatch_ns=ns(guard);status=enabled?findFullUnique(*seed_,read,*w.seed,w.seeds,audit.probe):seed_->find(read,*w.seed,w.seeds);}
   else status=w.eligible?findFullUnique(*seed_,read,*w.seed,w.seeds,audit.probe):seed_->find(read,*w.seed,w.seeds);
  }else status=seed_->find(read,*w.seed,w.seeds);
  if constexpr(Measure)audit.seed_ns=ns(at);
  if(std::holds_alternative<Failure>(status))return status;
  const auto view=reference_->view();
  if constexpr(Early)if(audit.probe.hit){
   at=Measure?Clock::now():Clock::time_point{};status=makeFullUniqueWindow(*audit.probe.hit,*genome_,config_.window,w.single);
   if constexpr(Measure)audit.window_ns=ns(at);
   if(std::holds_alternative<Failure>(status))return error(read,"full-unique single-window invariant");
   at=Measure?Clock::now():Clock::time_point{};status=stitch_->stitchSingle(typed,w.single,view,config_.stitch,config_.score,*w.stitch,out);
   if constexpr(Measure)audit.stitch_ns=ns(at);
   return status;
  }
  if(w.seeds.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=w.seeds.markers;}
  else {
   at=Measure?Clock::now():Clock::time_point{};status=window_->build(read,w.seeds,view,config_.window,*w.window,w.windows);
   if constexpr(Measure)audit.window_ns=ns(at);
   if(std::holds_alternative<Failure>(status))return status;
   if(w.windows.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=w.windows.markers;}
   else {at=Measure?Clock::now():Clock::time_point{};status=stitch_->stitchSingle(typed,w.windows,view,config_.stitch,config_.score,*w.stitch,out);if constexpr(Measure)audit.stitch_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;}
  }
  if constexpr(Alternate)if(audit.probe.hit){
   at=Clock::now();status=makeFullUniqueWindow(*audit.probe.hit,*genome_,config_.window,w.single);
   if(std::holds_alternative<Failure>(status))return error(read,"full-unique single-window invariant");
   w.stitch->reset();status=stitch_->stitchSingle(typed,w.single,view,config_.stitch,config_.score,*w.stitch,alternate);audit.single_ns=ns(at);
   if(std::holds_alternative<Failure>(status))return status;
  }
  return std::monostate{};
 }

};
}
bool fullUniqueStitchLimitsSupported(const SingleStitchConfig& c,const CompatibilityLimits& limits){return equal(c.common,supportedStitch())&&c.force_end_extension==std::array<bool,2>{false,false}&&equal(limits,CompatibilityLimits{650,1024,20,10000,255});}
Status makeFullUniqueWindow(const FullUniqueHit& hit,const GenomeReferenceData& ref,const WindowConfig& c,WindowBatch& out){
 const auto& chromosomes=ref.storage().metadata.chromosomes;
 const auto chromosomeAt=[&](std::uint64_t bin){const auto coordinate=(bin>>c.winBinChrNbits)<<(c.winBinChrNbits+c.winBinNbits);auto at=std::upper_bound(chromosomes.begin(),chromosomes.end(),coordinate,[](auto p,const auto& x){return p<x.start.value;});return at==chromosomes.begin()?chromosomes.front().id:(--at)->id;};
 const auto bin=hit.genome_start.value>>c.winBinNbits;
 if(bin>=c.winBinN||chromosomes.empty()||chromosomeAt(bin).value!=hit.chromosome.value)return Failure{ErrorKind::Internal,Stage::Window,{},1,"full-unique chromosome/bin invariant"};
 auto first=bin,last=bin;
 for(std::uint64_t n=0;first&&n<c.winFlankNbins&&chromosomeAt(first-1).value==hit.chromosome.value;++n)--first;
 for(std::uint64_t n=0;last+1<c.winBinN&&n<c.winFlankNbins&&chromosomeAt(last+1).value==hit.chromosome.value;++n)++last;
 out.generation=ref.view().generation;out.markers={};out.windows.resize(1);auto& w=out.windows[0];
 w.id=WindowId{0};w.chromosome=hit.chromosome;w.orientation=hit.orientation;w.first_bin=BinId{first};w.last_bin_inclusive=BinId{last};w.alive=true;w.minimum_recordable_length=0;w.last_anchor.reset();w.seeds.resize(1);w.seeds[0]={ReadOffset{0},hit.genome_start,hit.length,1,true,MateId::First,{}};
 return std::monostate{};
}
Result<std::shared_ptr<const ISingleCandidateMapper>> makeFullUniqueMapper(ReferenceLease ref,std::shared_ptr<const ISeedFinder> seed,std::shared_ptr<const IWindowBuilder> window,std::shared_ptr<const ISingleStitcher> stitch,const SingleCandidateMappingConfig& c,const SelectionConfig& selection,bool truly_single_end,FullUniqueMode mode){
 if(!ref||!seed||!window||!stitch)return Failure{ErrorKind::Config,Stage::Plan,{},1,"full-unique needs all kernels"};
 const auto* genome=dynamic_cast<const GenomeReferenceData*>(ref.get());const auto* sc=nativeByteSeedConfig(*seed);
 bool supported=truly_single_end&&genome&&nativeByteReference(*seed)==genome&&sc&&equal(*sc,supportedSeed())&&window->backendId()=="krinon-window-v1"&&(stitch->backendId()=="krinon-single-stitch-v1"||stitch->backendId()=="krinon-compact-single-stitch-v1"||stitch->backendId()=="krinon-compact-direct-single-stitch-v1")&&equal(c.stitch.common,supportedStitch())&&c.stitch.force_end_extension==std::array<bool,2>{false,false}&&equal(c.score,supportedScore())&&equal(c.limits,CompatibilityLimits{650,1024,20,10000,255})&&equal(selection,supportedSelection());
 if(genome){const auto bits=std::min<std::uint32_t>(16,genome->storage().chromosome_bin_bits);supported=supported&&equal(c.window,WindowConfig{50,bits,genome->storage().chromosome_bin_bits-bits,(genome->storage().forward.size()+genome->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0});}
 const auto* requested=mode==FullUniqueMode::Normal?"full-unique":mode==FullUniqueMode::Legacy?"legacy":"shadow";
 if(!supported){std::fprintf(stderr,"full_unique requested=%s actual=legacy reason=unsupported_binding\n",requested);return composeSingleCandidateMapper(std::move(ref),std::move(seed),std::move(window),std::move(stitch),c);}
 if(auto s=window->validateSeedContract(seed->outputContract(),c.window);std::holds_alternative<Failure>(s))return std::get<Failure>(s);
 std::fprintf(stderr,"full_unique requested=%s actual=%s seed=legacy_byte window=legacy stitch=%s true_SE=1\n",requested,requested,stitch->backendId()=="krinon-compact-direct-single-stitch-v1"?"compact-direct":(stitch->backendId()=="krinon-compact-single-stitch-v1"?"compact":"legacy"));
 return std::shared_ptr<const ISingleCandidateMapper>(std::make_shared<Mapper>(std::move(ref),std::move(seed),std::move(window),std::move(stitch),c,mode));
}
}
