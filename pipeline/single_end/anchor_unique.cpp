#include "anchor_unique.hpp"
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
 Workspace(std::string id,std::unique_ptr<StageWorkspace> s,std::unique_ptr<StageWorkspace> w,std::unique_ptr<StageWorkspace> t,bool e,const void* own):identity_{"anchor-unique-se-v1",1,std::move(id)},seed(std::move(s)),window(std::move(w)),stitch(std::move(t)),eligible(e),owner(own){single.windows.resize(1);single.windows[0].seeds.reserve(1);}
 const WorkspaceIdentity& identity()const noexcept override{return identity_;}
 void reset()noexcept override{shadow_completed=false;shadow_built=false;shadow_fragment={};seed->reset();window->reset();stitch->reset();}
};
class Mapper final:public AnchorUniqueMapper {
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
 std::string_view backendId()const noexcept override{return "anchor-unique-se-v1";}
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

 template<bool Measure,bool Shadow>Status mapImpl(const SingleMappingRead& typed,StageWorkspace& base,CandidateSet& out,CandidateSet& alternate,AnchorUniqueAudit& audit)const {
  const auto whole_start=Measure?Clock::now():Clock::time_point{};audit={};
  struct FinishTimer{AnchorUniqueAudit& a;Clock::time_point start;~FinishTimer(){a.probe.context=nullptr;a.probe.callback=nullptr;if constexpr(Measure){const auto total=ns(start),parts=a.seed_ns+a.window_ns+a.stitch_ns;a.management_ns=total>=parts?total-parts:0;}}}timer{audit,whole_start};
  auto& w=static_cast<Workspace&>(base);w.reset();w.trial={};if constexpr(Shadow)alternate={};
  Attempt context{*this,typed,w,audit,Measure};audit.probe.profile=Measure;audit.probe.stop_on_accept=!Shadow;audit.probe.context=&context;audit.probe.callback=attempt;
  auto at=Measure?Clock::now():Clock::time_point{};auto status=w.eligible?findAnchorUnique(*seed_,typed.view(),*w.seed,w.seeds,audit.probe):seed_->find(typed.view(),*w.seed,w.seeds);
  if constexpr(Measure)audit.seed_ns=ns(at);if(std::holds_alternative<Failure>(status))return status;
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
Status makeAnchorUniqueWindow(const AnchorUniqueHit& h,const GenomeReferenceData& ref,const WindowConfig& c,WindowBatch& out){
 auto status=makeFullUniqueWindow(h.prefix,ref,c,out);if(std::holds_alternative<Failure>(status))return status;
 out.windows[0].seeds[0].read_start=ReadOffset{h.full.orientation==Orientation::Reverse?h.full.length-h.prefix.length:0};return std::monostate{};
}
bool anchorUniquePostcondition(const AnchorUniqueHit& h,const MappingRead& r,const CandidateSet& set) noexcept {
 const auto L=h.full.length,m=h.mismatches;
 if(!m||m>2||m>r.budget.mismatch_limit||set.markers.normal_early_stop||set.markers.legacy_map_marker||!set.markers.diagnostics.empty()||set.candidates.size()!=1||!set.best||set.best->value!=0||set.windows.size()!=1||set.windows[0].ordered.size()!=1||set.windows[0].ordered[0].value!=0)return false;
 const auto& c=set.candidates[0];const auto& x=c.metrics;
 if(c.id.value||c.chromosome.value!=h.full.chromosome.value||c.orientation!=h.full.orientation||c.original_read_orientation!=h.full.orientation||c.single_mate!=MateId::First||c.read_start.value||c.original_read_start.value||c.read_length!=L||c.genome_start.value!=h.full.genome_start.value||c.genome_length!=L||c.blocks.size()!=1||!c.boundaries.empty()||x.matches!=L-m||x.mismatches!=m||x.mapped_length!=L||x.gap_count||x.gap_bases||x.deletion_count||x.deletion_bases||x.insertion_count||x.insertion_bases||x.has_splice)return false;
 const auto& b=c.blocks[0];return b.read_start.value==0&&b.genome_start.value==h.full.genome_start.value&&b.length==L&&b.mate==MateId::First&&!b.sjdb;
}
Result<std::shared_ptr<const ISingleCandidateMapper>> makeAnchorUniqueMapper(ReferenceLease r,std::shared_ptr<const ISeedFinder> s,std::shared_ptr<const IWindowBuilder> w,std::shared_ptr<const ISingleStitcher> t,const SingleCandidateMappingConfig& c,const SelectionConfig& select,bool se){
 auto original=makeFullUniqueMapper(r,s,w,t,c,select,se,FullUniqueMode::Normal);if(auto* f=std::get_if<Failure>(&original))return *f;
 if(std::get<std::shared_ptr<const ISingleCandidateMapper>>(original)->backendId()!="full-unique-se-v1"){std::fprintf(stderr,"anchor_unique requested=anchor-unique actual=legacy reason=unsupported_binding\n");return original;}
 std::fprintf(stderr,"anchor_unique requested=anchor-unique actual=anchor-unique seed=legacy_byte window=legacy stitch=%s true_SE=1 Pmin=32 ratio=1/2 mismatch_max=2\n",t->backendId()=="krinon-compact-direct-single-stitch-v1"?"compact-direct":(t->backendId()=="krinon-compact-single-stitch-v1"?"compact":"legacy"));
 return std::shared_ptr<const ISingleCandidateMapper>(std::make_shared<Mapper>(std::move(r),std::move(s),std::move(w),std::move(t),c));
}
}
