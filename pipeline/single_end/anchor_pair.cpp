#if KRINON_ENABLE_FLANK_OBSERVER
#include "../../stitching/flank_observer.hpp"
#endif
#include "anchor_pair.hpp"
#include "interleaved_mapper.hpp"
#include "../../seed_search/star_search.hpp"
#include <chrono>
#include <cstdio>
namespace krinon::star2711b {
namespace {
using Clock=std::chrono::steady_clock;
std::uint64_t ns(Clock::time_point p){return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-p).count();}
class Workspace final:public StageWorkspace {
 WorkspaceIdentity identity_;
public:
 std::unique_ptr<StageWorkspace> seed,window,stitch;SeedBatch seeds;WindowBatch windows,single;CandidateSet trial;bool eligible;const void* owner;bool shadow_completed=false,shadow_built=false;FragmentId shadow_fragment{};
 Workspace(std::string id,std::unique_ptr<StageWorkspace> s,std::unique_ptr<StageWorkspace> w,std::unique_ptr<StageWorkspace> t,bool e,const void* own):identity_{"anchor-pair-se-v1",1,std::move(id)},seed(std::move(s)),window(std::move(w)),stitch(std::move(t)),eligible(e),owner(own){single.windows.resize(1);single.windows[0].seeds.reserve(1);}
 const WorkspaceIdentity& identity()const noexcept override{return identity_;}
 void reset()noexcept override{shadow_completed=false;shadow_built=false;shadow_fragment={};seed->reset();window->reset();stitch->reset();}
};
class Mapper final:public InterleavedCandidateMapper {
 ReferenceLease reference_;const GenomeReferenceData* genome_;std::shared_ptr<const ISeedFinder> seed_;std::shared_ptr<const IWindowBuilder> window_;std::shared_ptr<const ISingleStitcher> stitch_;SingleCandidateMappingConfig config_;
 struct Attempt {const Mapper& mapper;const SingleMappingRead& read;Workspace& workspace;AnchorUniqueAudit& audit;bool measured;};
 static Result<AnchorUniqueDecision> attempt(void* p,const AnchorUniqueHit& hit){
  auto& a=*static_cast<Attempt*>(p);auto& w=a.workspace;const auto& self=a.mapper;auto at=a.measured?Clock::now():Clock::time_point{};
  auto status=makeAnchorUniqueWindow(hit,*self.genome_,self.config_.window,w.single);
  if(a.measured)a.audit.single_window_ns+=ns(at);if(auto* f=std::get_if<Failure>(&status))return *f;
  at=a.measured?Clock::now():Clock::time_point{};
  status=self.stitch_->stitchSingle(a.read,w.single,self.reference_->view(),self.config_.stitch,self.config_.score,*w.stitch,w.trial);
  if(a.measured)a.audit.single_stitch_ns+=ns(at);if(auto* f=std::get_if<Failure>(&status))return *f;
  at=a.measured?Clock::now():Clock::time_point{};const bool accepted=anchorUniquePostcondition(hit,a.read.view(),w.trial);
  if(!accepted)w.trial={};if(a.measured)a.audit.postcondition_ns+=ns(at);
  return accepted?AnchorUniqueDecision::Accept:AnchorUniqueDecision::Decline;
 }
public:
 Mapper(ReferenceLease r,std::shared_ptr<const ISeedFinder> s,std::shared_ptr<const IWindowBuilder> w,std::shared_ptr<const ISingleStitcher> t,SingleCandidateMappingConfig c):reference_(std::move(r)),genome_(dynamic_cast<const GenomeReferenceData*>(reference_.get())),seed_(std::move(s)),window_(std::move(w)),stitch_(std::move(t)),config_(std::move(c)){}
 std::string_view backendId()const noexcept override{return "anchor-pair-se-v1";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override {
  const auto view=reference_->view();auto s=seed_->createWorkspace(config_.limits,b);if(auto* e=std::get_if<Failure>(&s))return *e;auto w=window_->createWorkspace(config_.window,view,config_.limits,b);if(auto* e=std::get_if<Failure>(&w))return *e;auto t=stitch_->createWorkspace(config_.stitch,config_.score,view,config_.limits,b);if(auto* e=std::get_if<Failure>(&t))return *e;
  return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(std::string(view.semantic_id),std::get<std::unique_ptr<StageWorkspace>>(std::move(s)),std::get<std::unique_ptr<StageWorkspace>>(std::move(w)),std::get<std::unique_ptr<StageWorkspace>>(std::move(t)),b.scratch_bytes_max==UINT64_MAX&&b.hit_page_size==128,this));
 }
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out)const override{CandidateSet unused;AnchorUniqueAudit audit;return mapImpl<false,false>(r,w,out,unused,audit);}
 Status mapMeasured(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out,AnchorUniqueAudit& a)const override{CandidateSet unused;return mapImpl<true,false>(r,w,out,unused,a);}
 Status mapShadow(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out,CandidateSet& alternate,AnchorUniqueAudit& a)const override{auto status=mapImpl<true,true>(r,w,out,alternate,a);if(!std::holds_alternative<Failure>(status)){auto& own=static_cast<Workspace&>(w);own.shadow_fragment=r.view().fragment;own.shadow_completed=true;}return status;}
 Status visitShadowWindows(StageWorkspace& base,FragmentId expected,void* context,AnchorShadowWindowVisitor visitor)const override {
  auto* w=dynamic_cast<Workspace*>(&base);
  if(!w||w->owner!=this||!w->shadow_completed||w->shadow_fragment.file_group!=expected.file_group||w->shadow_fragment.ordinal!=expected.ordinal||!visitor)return Failure{ErrorKind::Internal,Stage::Window,expected,1,"shadow window visitor requires current successful shadow workspace/fragment"};
  try{auto result=visitor(context,w->shadow_built?&w->windows:nullptr);if(auto* f=std::get_if<Failure>(&result))f->fragment=expected;return result;}
  catch(const std::exception& e){return Failure{ErrorKind::Internal,Stage::Window,expected,1,std::string("shadow window visitor exception: ")+e.what()};}
 }

 bool interleavedMetadataBounded()const noexcept override{return reference_->view().semantic_id.size()==64&&seed_->outputContract().search_domain_id==star_seed_search_domain;}
 static Result<AnchorUniqueDecision> asyncAttempt(void* p,const AnchorUniqueHit& hit){
  auto& lane=*static_cast<InterleavedCandidateLane*>(p);auto& w=static_cast<Workspace&>(*lane.shared);const auto& self=*static_cast<const Mapper*>(lane.mapper);
  w.window->reset();w.stitch->reset();w.trial={};Attempt attemptContext{self,*lane.read,w,lane.audit,false};return attempt(&attemptContext,hit);
 }
 Result<std::unique_ptr<InterleavedCandidateLane>> createLane(StageWorkspace& base)const override{
  auto& w=static_cast<Workspace&>(base);if(!w.eligible)return Failure{ErrorKind::Config,Stage::Plan,{},1,"interleaved workspace requires default budget"};
  auto session=makeInterleavedSeedSession(*seed_,*w.seed);if(auto* f=std::get_if<Failure>(&session))return *f;
  auto lane=std::make_unique<InterleavedCandidateLane>();lane->search=std::get<std::unique_ptr<InterleavedSeedSession>>(std::move(session));return lane;
 }
 Status startLane(const SingleMappingRead& read,StageWorkspace& base,InterleavedCandidateLane& lane)const override{
  lane.audit={};lane.mapper=this;lane.read=&read;lane.shared=&base;lane.audit.probe.context=&lane;lane.audit.probe.callback=asyncAttempt;lane.audit.probe.stop_on_accept=true;
  return lane.search->start(lane.frame,read.view(),lane.seeds,lane.audit.probe);
 }
 Status finishLane(StageWorkspace& base,InterleavedCandidateLane& lane,CandidateSet& out)const override{
  auto& w=static_cast<Workspace&>(base);auto status=lane.search->finish(lane.seeds,lane.audit.probe);if(std::holds_alternative<Failure>(status))return status;
  const auto& typed=*lane.read;const auto view=reference_->view();
  if(lane.audit.probe.accepted){out=std::move(w.trial);return std::monostate{};}
  w.window->reset();w.stitch->reset();
  if(lane.audit.probe.whole.hit){status=makeFullUniqueWindow(*lane.audit.probe.whole.hit,*genome_,config_.window,w.single);if(std::holds_alternative<Failure>(status))return status;return stitch_->stitchSingle(typed,w.single,view,config_.stitch,config_.score,*w.stitch,out);}
  if(lane.seeds.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=lane.seeds.markers;return std::monostate{};}
  status=window_->build(typed.view(),lane.seeds,view,config_.window,*w.window,w.windows);if(std::holds_alternative<Failure>(status))return status;
  if(w.windows.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=w.windows.markers;return std::monostate{};}
  return stitch_->stitchSingle(typed,w.windows,view,config_.stitch,config_.score,*w.stitch,out);
 }

 template<bool Measure,bool Shadow>Status mapImpl(const SingleMappingRead& typed,StageWorkspace& base,CandidateSet& out,CandidateSet& alternate,AnchorUniqueAudit& audit)const {
  const auto whole_start=Measure?Clock::now():Clock::time_point{};audit={};
  struct FinishTimer{AnchorUniqueAudit& a;Clock::time_point start;~FinishTimer(){a.probe.context=nullptr;a.probe.callback=nullptr;if constexpr(Measure){const auto total=ns(start),parts=a.seed_ns+a.window_ns+a.stitch_ns;a.management_ns=total>=parts?total-parts:0;}}}timer{audit,whole_start};
  auto& w=static_cast<Workspace&>(base);w.reset();w.trial={};if constexpr(Shadow)alternate={};
  Attempt context{*this,typed,w,audit,Measure};audit.probe.profile=Measure;audit.probe.stop_on_accept=!Shadow;audit.probe.context=&context;audit.probe.callback=attempt;
  auto at=Measure?Clock::now():Clock::time_point{};auto status=w.eligible?findAnchorPair(*seed_,typed.view(),*w.seed,w.seeds,audit.probe):seed_->find(typed.view(),*w.seed,w.seeds);
  if constexpr(Measure)audit.seed_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;
#if KRINON_ENABLE_FLANK_OBSERVER
  if constexpr(!Measure&&!Shadow)if(auto* observer=krinon_stitch::activeFlank()){
   if(audit.probe.whole.hit)++observer->totals.whole;
   else if(audit.probe.accepted)++observer->totals.pair;
   else ++observer->totals.regular;
  }
#endif
  const auto view=reference_->view();
  if(audit.probe.whole.hit){at=Measure?Clock::now():Clock::time_point{};status=makeFullUniqueWindow(*audit.probe.whole.hit,*genome_,config_.window,w.single);if constexpr(Measure)audit.window_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;at=Measure?Clock::now():Clock::time_point{};status=stitch_->stitchSingle(typed,w.single,view,config_.stitch,config_.score,*w.stitch,out);if constexpr(Measure)audit.stitch_ns=ns(at);return status;}
  if(audit.probe.accepted){if constexpr(!Shadow){out=std::move(w.trial);return std::monostate{};}else alternate=std::move(w.trial);}
  if(w.seeds.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=w.seeds.markers;return std::monostate{};}
  at=Measure?Clock::now():Clock::time_point{};status=window_->build(typed.view(),w.seeds,view,config_.window,*w.window,w.windows);if constexpr(Measure)audit.window_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;
  if constexpr(Shadow)w.shadow_built=true;
  if(w.windows.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=w.windows.markers;return std::monostate{};}
  at=Measure?Clock::now():Clock::time_point{};status=stitch_->stitchSingle(typed,w.windows,view,config_.stitch,config_.score,*w.stitch,out);if constexpr(Measure)audit.stitch_ns=ns(at);return status;
 }
};
}
Result<std::shared_ptr<const ISingleCandidateMapper>> makeAnchorPairMapper(ReferenceLease r,std::shared_ptr<const ISeedFinder> s,std::shared_ptr<const IWindowBuilder> w,std::shared_ptr<const ISingleStitcher> t,const SingleCandidateMappingConfig& c,const SelectionConfig& select,bool se){
 auto original=makeFullUniqueMapper(r,s,w,t,c,select,se,FullUniqueMode::Normal);if(auto* f=std::get_if<Failure>(&original))return *f;
 if(std::get<std::shared_ptr<const ISingleCandidateMapper>>(original)->backendId()!="full-unique-se-v1"){std::fprintf(stderr,"anchor_pair requested=anchor-pair actual=legacy reason=unsupported_binding\n");return original;}
 std::fprintf(stderr,"anchor_pair requested=anchor-pair actual=anchor-pair seed=legacy_byte window=legacy stitch=%s true_SE=1 Pmin=32 ratio=1/2 mismatch_max=2 Qmin=14\n",t->backendId()=="krinon-compact-direct-single-stitch-v1"?"compact-direct":(t->backendId()=="krinon-compact-single-stitch-v1"?"compact":"legacy"));
 return std::shared_ptr<const ISingleCandidateMapper>(std::make_shared<Mapper>(std::move(r),std::move(s),std::move(w),std::move(t),c));
}
}
