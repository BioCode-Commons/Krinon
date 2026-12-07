#include "splice_pair.hpp"
#include <chrono>
#include <algorithm>
#include <cstdio>
namespace krinon::star2711b {
namespace {
using Clock=std::chrono::steady_clock;
std::uint64_t ns(Clock::time_point p){return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-p).count();}
class Workspace final:public StageWorkspace {
 WorkspaceIdentity identity_;
public:
 std::unique_ptr<StageWorkspace> seed,window,stitch;SeedBatch seeds;WindowBatch windows,single;CandidateSet trial;bool eligible;const void* owner;bool shadow_completed=false,shadow_built=false;FragmentId shadow_fragment{};
 Workspace(std::string id,std::unique_ptr<StageWorkspace> s,std::unique_ptr<StageWorkspace> w,std::unique_ptr<StageWorkspace> t,bool e,const void* own):identity_{"splice-pair-se-v1",1,std::move(id)},seed(std::move(s)),window(std::move(w)),stitch(std::move(t)),eligible(e),owner(own){single.windows.resize(1);single.windows[0].seeds.reserve(2);}
 const WorkspaceIdentity& identity()const noexcept override{return identity_;}
 void reset()noexcept override{shadow_completed=false;shadow_built=false;shadow_fragment={};seed->reset();window->reset();stitch->reset();}
};
class Mapper final:public SplicePairMapper {
 ReferenceLease reference_;const GenomeReferenceData* genome_;std::shared_ptr<const ISeedFinder> seed_;std::shared_ptr<const IWindowBuilder> window_;std::shared_ptr<const ISingleStitcher> stitch_;SingleCandidateMappingConfig config_;
 struct Attempt {const Mapper& mapper;const SingleMappingRead& read;Workspace& workspace;SplicePairAudit& audit;bool measured;};
 static Result<AnchorUniqueDecision> attempt(void* p,const AnchorUniqueHit& hit){
  auto& a=*static_cast<Attempt*>(p);auto& w=a.workspace;const auto& self=a.mapper;auto at=a.measured?Clock::now():Clock::time_point{};
  auto status=makeAnchorUniqueWindow(hit,*self.genome_,self.config_.window,w.single);
  if(a.measured)a.audit.old_window_ns+=ns(at);if(auto* f=std::get_if<Failure>(&status))return *f;
  at=a.measured?Clock::now():Clock::time_point{};
  status=self.stitch_->stitchSingle(a.read,w.single,self.reference_->view(),self.config_.stitch,self.config_.score,*w.stitch,w.trial);
  if(a.measured)a.audit.old_stitch_ns+=ns(at);if(auto* f=std::get_if<Failure>(&status))return *f;
  at=a.measured?Clock::now():Clock::time_point{};const bool accepted=anchorUniquePostcondition(hit,a.read.view(),w.trial);
  if(!accepted)w.trial={};if(a.measured)a.audit.old_postcondition_ns+=ns(at);
  return accepted?AnchorUniqueDecision::Accept:AnchorUniqueDecision::Decline;
 }
 static Result<AnchorUniqueDecision> spliceAttempt(void* p,const SplicePairHit& hit){
  auto& a=*static_cast<Attempt*>(p);auto& w=a.workspace;const auto& self=a.mapper;
  auto at=a.measured?Clock::now():Clock::time_point{};
  auto status=makeSplicePairWindow(hit,*self.genome_,self.config_.window,w.single);
  if(a.measured)a.audit.single_window_ns+=ns(at);if(auto* f=std::get_if<Failure>(&status))return *f;
  at=a.measured?Clock::now():Clock::time_point{};
  status=self.stitch_->stitchSingle(a.read,w.single,self.reference_->view(),self.config_.stitch,self.config_.score,*w.stitch,w.trial);
  if(a.measured)a.audit.single_stitch_ns+=ns(at);if(auto* f=std::get_if<Failure>(&status))return *f;
  at=a.measured?Clock::now():Clock::time_point{};const bool accepted=splicePairPostcondition(hit,a.read.view(),w.trial);
  if(!accepted)w.trial={};if(a.measured)a.audit.postcondition_ns+=ns(at);
  return accepted?AnchorUniqueDecision::Accept:AnchorUniqueDecision::Decline;
 }
public:
 Mapper(ReferenceLease r,std::shared_ptr<const ISeedFinder> s,std::shared_ptr<const IWindowBuilder> w,std::shared_ptr<const ISingleStitcher> t,SingleCandidateMappingConfig c):reference_(std::move(r)),genome_(dynamic_cast<const GenomeReferenceData*>(reference_.get())),seed_(std::move(s)),window_(std::move(w)),stitch_(std::move(t)),config_(std::move(c)){}
 std::string_view backendId()const noexcept override{return "splice-pair-se-v1";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override {
  const auto view=reference_->view();auto s=seed_->createWorkspace(config_.limits,b);if(auto* e=std::get_if<Failure>(&s))return *e;auto w=window_->createWorkspace(config_.window,view,config_.limits,b);if(auto* e=std::get_if<Failure>(&w))return *e;auto t=stitch_->createWorkspace(config_.stitch,config_.score,view,config_.limits,b);if(auto* e=std::get_if<Failure>(&t))return *e;
  return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(std::string(view.semantic_id),std::get<std::unique_ptr<StageWorkspace>>(std::move(s)),std::get<std::unique_ptr<StageWorkspace>>(std::move(w)),std::get<std::unique_ptr<StageWorkspace>>(std::move(t)),b.scratch_bytes_max==UINT64_MAX&&b.hit_page_size==128,this));
 }
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out)const override{CandidateSet unused;SplicePairAudit audit;return mapImpl<false,false>(r,w,out,unused,audit);}
 Status mapMeasured(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out,SplicePairAudit& a)const override{CandidateSet unused;return mapImpl<true,false>(r,w,out,unused,a);}
 Status mapShadow(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out,CandidateSet& alternate,SplicePairAudit& a)const override{auto status=mapImpl<true,true>(r,w,out,alternate,a);if(!std::holds_alternative<Failure>(status)){auto& own=static_cast<Workspace&>(w);own.shadow_fragment=r.view().fragment;own.shadow_completed=true;}return status;}
 Status visitShadowWindows(StageWorkspace& base,FragmentId expected,void* context,AnchorShadowWindowVisitor visitor)const override {
  auto* w=dynamic_cast<Workspace*>(&base);
  if(!w||w->owner!=this||!w->shadow_completed||w->shadow_fragment.file_group!=expected.file_group||w->shadow_fragment.ordinal!=expected.ordinal||!visitor)return Failure{ErrorKind::Internal,Stage::Window,expected,1,"shadow window visitor requires current successful shadow workspace/fragment"};
  try{auto result=visitor(context,w->shadow_built?&w->windows:nullptr);if(auto* f=std::get_if<Failure>(&result))f->fragment=expected;return result;}
  catch(const std::exception& e){return Failure{ErrorKind::Internal,Stage::Window,expected,1,std::string("shadow window visitor exception: ")+e.what()};}
 }

 template<bool Measure,bool Shadow>Status mapImpl(const SingleMappingRead& typed,StageWorkspace& base,CandidateSet& out,CandidateSet& alternate,SplicePairAudit& audit)const {
  const auto whole_start=Measure?Clock::now():Clock::time_point{};audit={};
  struct FinishTimer{SplicePairAudit& a;Clock::time_point start;~FinishTimer(){a.probe.context=nullptr;a.probe.callback=nullptr;a.probe.old.context=nullptr;a.probe.old.callback=nullptr;if constexpr(Measure){const auto total=ns(start),parts=a.seed_ns+a.window_ns+a.stitch_ns;a.timing_valid=total>=parts&&a.probe.timing_valid;a.management_ns=total>=parts?total-parts:0;}}}timer{audit,whole_start};
  auto& w=static_cast<Workspace&>(base);w.reset();w.trial={};if constexpr(Shadow)alternate={};
  Attempt context{*this,typed,w,audit,Measure};audit.probe.old.profile=Measure;audit.probe.old.stop_on_accept=true;audit.probe.old.context=&context;audit.probe.old.callback=attempt;
  audit.probe.limits=splicePairLimits(config_.window,config_.stitch.common);audit.probe.stop_on_accept=!Shadow;audit.probe.context=&context;audit.probe.callback=spliceAttempt;
  auto at=Measure?Clock::now():Clock::time_point{};auto status=w.eligible?findSplicePair(*seed_,typed.view(),*w.seed,w.seeds,audit.probe):seed_->find(typed.view(),*w.seed,w.seeds);
  if constexpr(Measure)audit.seed_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;
  const auto view=reference_->view();
  if(audit.probe.old.whole.hit){at=Measure?Clock::now():Clock::time_point{};status=makeFullUniqueWindow(*audit.probe.old.whole.hit,*genome_,config_.window,w.single);if constexpr(Measure)audit.window_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;at=Measure?Clock::now():Clock::time_point{};status=stitch_->stitchSingle(typed,w.single,view,config_.stitch,config_.score,*w.stitch,out);if constexpr(Measure)audit.stitch_ns=ns(at);return status;}
  if(audit.probe.old.accepted){out=std::move(w.trial);return std::monostate{};}
  if(audit.probe.accepted){if constexpr(!Shadow){out=std::move(w.trial);return std::monostate{};}else alternate=std::move(w.trial);}
  if(w.seeds.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=w.seeds.markers;return std::monostate{};}
  at=Measure?Clock::now():Clock::time_point{};status=window_->build(typed.view(),w.seeds,view,config_.window,*w.window,w.windows);if constexpr(Measure)audit.window_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;
  if constexpr(Shadow)w.shadow_built=true;
  if(w.windows.markers.normal_early_stop){out={};out.generation=view.generation;out.markers=w.windows.markers;return std::monostate{};}
  at=Measure?Clock::now():Clock::time_point{};status=stitch_->stitchSingle(typed,w.windows,view,config_.stitch,config_.score,*w.stitch,out);if constexpr(Measure)audit.stitch_ns=ns(at);return status;
 }
};
}
Status makeSplicePairWindow(const SplicePairHit& h,const GenomeReferenceData& ref,const WindowConfig& c,WindowBatch& out){
 auto left=h.left();left.orientation=h.orientation;
 auto status=makeFullUniqueWindow(left,ref,c,out);if(std::holds_alternative<Failure>(status))return status;
 auto& w=out.windows[0];
 const auto& chromosomes=ref.storage().metadata.chromosomes;
 const auto chromosomeAt=[&](std::uint64_t bin){const auto coordinate=(bin>>c.winBinChrNbits)<<(c.winBinChrNbits+c.winBinNbits);auto at=std::upper_bound(chromosomes.begin(),chromosomes.end(),coordinate,[](auto p,const auto& x){return p<x.start.value;});return at==chromosomes.begin()?chromosomes.front().id:(--at)->id;};
 auto last=h.right().genome_start.value>>c.winBinNbits;
 if(last>=c.winBinN||chromosomeAt(last).value!=h.left().chromosome.value)return Failure{ErrorKind::Internal,Stage::Window,{},1,"splice pair chromosome/bin invariant"};
 for(std::uint64_t n=0;last+1<c.winBinN&&n<c.winFlankNbins&&chromosomeAt(last+1).value==h.left().chromosome.value;++n)++last;
 w.last_bin_inclusive=BinId{last};w.seeds.resize(2);
 w.seeds[0]={ReadOffset{0},h.left().genome_start,h.left().length,1,true,MateId::First,{}};
 w.seeds[1]={ReadOffset{h.right_read_start},h.right().genome_start,h.right().length,1,true,MateId::First,{}};
 return std::monostate{};
}
bool splicePairPostcondition(const SplicePairHit& h,const MappingRead& r,const CandidateSet& set) noexcept {
 const auto L=h.length;
 if(r.budget.legacy_Lread!=L||set.markers.normal_early_stop||set.markers.legacy_map_marker||!set.markers.diagnostics.empty()||set.candidates.size()!=1||!set.best||set.best->value||set.windows.size()!=1||set.windows[0].window.value||set.windows[0].ordered.size()!=1||set.windows[0].ordered[0].value)return false;
 const auto& c=set.candidates[0];const auto& m=c.metrics;
 if(c.id.value||c.window.value||c.chromosome.value!=h.left().chromosome.value||c.orientation!=h.orientation||c.original_read_orientation!=h.orientation||c.single_mate!=MateId::First||c.read_start.value||c.original_read_start.value||c.read_length!=L||c.genome_start.value!=h.left().genome_start.value||c.genome_length!=L+h.intron||c.blocks.size()!=2||c.boundaries.size()!=1||m.matches!=L||m.mismatches||m.mapped_length!=L||m.gap_count!=1||m.gap_bases!=h.intron||m.deletion_count||m.deletion_bases||m.insertion_count||m.insertion_bases||!m.has_splice)return false;
 const auto& a=c.blocks[0];const auto& b=c.blocks[1];const auto& j=c.boundaries[0];
 return a.read_start.value==0&&a.length>=14&&b.length>=14&&a.length+b.length==L&&b.read_start.value==a.length&&a.genome_start.value==h.left().genome_start.value&&b.genome_start.value+b.length==h.right().genome_start.value+h.right().length&&b.genome_start.value-(a.genome_start.value+a.length)==h.intron&&a.mate==MateId::First&&b.mate==MateId::First&&!a.sjdb&&!b.sjdb&&j.kind==BoundaryKind::Intron&&unsigned(j.motif)>=1&&unsigned(j.motif)<=6;
}
Result<std::shared_ptr<const ISingleCandidateMapper>> makeSplicePairMapper(ReferenceLease r,std::shared_ptr<const ISeedFinder> s,std::shared_ptr<const IWindowBuilder> w,std::shared_ptr<const ISingleStitcher> t,const SingleCandidateMappingConfig& c,const SelectionConfig& select,bool se){
 auto original=makeAnchorPairMapper(r,s,w,t,c,select,se);if(auto* f=std::get_if<Failure>(&original))return *f;
 if(std::get<std::shared_ptr<const ISingleCandidateMapper>>(original)->backendId()!="anchor-pair-se-v1"||t->backendId()!="krinon-single-stitch-v1"){
  std::fprintf(stderr,"splice_pair requested=splice-pair actual=legacy reason=unsupported_binding\n");
  return composeSingleCandidateMapper(std::move(r),std::move(s),std::move(w),std::move(t),c);
 }
 std::fprintf(stderr,"splice_pair requested=splice-pair actual=splice-pair seed=legacy_byte window=legacy stitch=legacy true_SE=1 Pmin=14 Qmin=14 coverage=full\n");
 return std::shared_ptr<const ISingleCandidateMapper>(std::make_shared<Mapper>(std::move(r),std::move(s),std::move(w),std::move(t),c));
}
}
