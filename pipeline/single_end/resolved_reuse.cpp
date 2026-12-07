#include "resolved_reuse.hpp"
#include "resolved_codec.hpp"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <stdexcept>
namespace krinon::star2711b {
namespace {
using Clock=std::chrono::steady_clock;
std::uint64_t ns(Clock::time_point t){return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();}
constexpr std::size_t segments=68;constexpr std::uint64_t admission_ns=32000;
enum Count {Reads,Hits,Ineligible,Cheap,ValueLimit,Diagnostics,Failed,Empty,Expired,Collision,Replaced,Wrap,Duplicate,Inserted,CountSize};
const char* cn[]={"reads","hits","ineligible","cost_rejected","value_limit","diagnostics","failure","empty_slots_seen","expired_slots_seen","hash_collision","directory_replacement","ring_wrap","concurrent_duplicate","inserted"};
enum Time {KeyTime,LookupTime,WaitTime,FreshTime,HitFreshTime,DecodeTime,FinalizeTime,AdmissionTime,VerifyTime,ShadowCleanupTime,BaselineCandidateReleaseTime,CommonReadReleaseTime,HitCandidateReleaseTime,WholeTime,TimeSize};
const char* tn[]={"key_guard_hash_ns","lookup_ns_including_wait","lock_wait_ns_subset","fresh_trace_ns","current_hit_fresh_ns","decode_ns","hit_finalize_ns","miss_admission_encode_insert_ns","verification_ns","shadow_only_effects_cleanup_ns","baseline_candidate_selection_release_ns","common_read_release_ns","current_hit_candidate_selection_release_ns","whole_wrapper_ns"};
struct Summary {std::array<std::uint64_t,CountSize> counts{},fresh_by_category{};std::array<std::uint64_t,TimeSize> times{};std::array<std::uint64_t,5> original_candidates{};std::array<std::uint64_t,12> selected{};std::array<std::uint64_t,16> encoded_sizes{};
 void add(const Summary& s){for(unsigned i=0;i<CountSize;++i){counts[i]+=s.counts[i];fresh_by_category[i]+=s.fresh_by_category[i];}for(unsigned i=0;i<TimeSize;++i)times[i]+=s.times[i];for(unsigned i=0;i<5;++i)original_candidates[i]+=s.original_candidates[i];for(unsigned i=0;i<12;++i)selected[i]+=s.selected[i];for(unsigned i=0;i<16;++i)encoded_sizes[i]+=s.encoded_sizes[i];}
 void event(const resolved_detail::TableEvent& e){counts[Empty]+=e.empty;counts[Expired]+=e.expired;counts[Collision]+=e.collision;counts[Replaced]+=e.replaced;counts[Wrap]+=e.wrap;counts[Duplicate]+=e.duplicate;counts[Inserted]+=e.inserted;times[WaitTime]+=e.wait_ns;}
};
Failure error(FragmentId id,std::string m){return {ErrorKind::Internal,Stage::Plan,id,1,std::move(m)};}
void summary(std::ostream& o,const Summary& s){o<<'{';for(unsigned i=0;i<CountSize;++i){if(i)o<<',';o<<'"'<<cn[i]<<"\":"<<s.counts[i];}for(unsigned i=0;i<TimeSize;++i)o<<",\""<<tn[i]<<"\":"<<s.times[i];o<<",\"fresh_by_category_ns\":{";for(unsigned i=0;i<CountSize;++i){if(i)o<<',';o<<'"'<<cn[i]<<"\":"<<s.fresh_by_category[i];}o<<'}';auto array=[&](const char* name,const auto& v){o<<",\""<<name<<"\":[";for(unsigned i=0;i<v.size();++i){if(i)o<<',';o<<v[i];}o<<']';};array("original_candidate_bins_0_1to10_11to100_101to1000_over1000",s.original_candidates);array("selected_count_0_to_10_overflow11",s.selected);array("encoded_bytes_log2_bins",s.encoded_sizes);
 const auto& t=s.times;const auto explicit_normal=t[KeyTime]+t[LookupTime]+t[DecodeTime]+t[FinalizeTime]+t[AdmissionTime];const auto explained=explicit_normal+t[FreshTime]+t[VerifyTime]+t[ShadowCleanupTime]+t[BaselineCandidateReleaseTime]+t[CommonReadReleaseTime];const auto residual=t[WholeTime]>explained?t[WholeTime]-explained:0;const auto overhead=explicit_normal+residual;
 o<<",\"fresh_total_including_baseline_release_ns\":"<<t[FreshTime]+t[BaselineCandidateReleaseTime]+t[CommonReadReleaseTime]<<",\"normal_residual_ns_conservative\":"<<residual<<",\"all_normal_overhead_ns\":"<<overhead<<",\"net_saved_worker_ns\":"<<static_cast<std::int64_t>(t[HitFreshTime]+t[HitCandidateReleaseTime])-static_cast<std::int64_t>(overhead)<<'}';}
bool supported(const SinglePipelineConfig& c){const auto& s=c.select;const auto& f=c.filter;return s.outFilterMultimapScoreRange==1&&s.outFilterMultimapNmax==10&&!s.outSAMmultNmax&&s.outMultimapperOrder=="Old_2.4"&&s.outSAMprimaryFlag=="OneBestScore"&&f.outFilterScoreMin==0&&f.outFilterScoreMinOverLread==.66&&f.outFilterMatchNmin==0&&f.outFilterMismatchNmax==10&&f.outFilterMatchNminOverLread==.66&&f.outFilterMismatchNoverLmax==.3&&f.outFilterMismatchNoverReadLmax==1.0&&c.limits.max_combined_read_length==650&&c.limits.max_name_length==1024&&c.limits.max_blocks==20&&c.limits.max_multimaps==10000&&c.limits.max_sj_repeat_search==255;}
}
struct ResolvedReusePipeline::Impl {
 const Clock::time_point construction_start=Clock::now();double binding_init_seconds=0;
 std::shared_ptr<const ISingleReadPipeline> inner;ReferenceLease reference;std::shared_ptr<const ISingleSamProjector> projector;SinglePipelineConfig config;ResolvedReuseConfig options;resolved_detail::Table table;
 mutable std::mutex mutex;mutable unsigned workers=0,peak_workers=0;mutable std::array<Summary,segments> totals{};mutable bool mismatch=false;mutable std::uint64_t workspace_init_ns_sum=0;
 struct Workspace final:StageWorkspace {Impl& owner;std::unique_ptr<StageWorkspace> inner,sam;bool eligible;resolved_detail::ValueBuffer bytes;resolved_detail::Resolved restored;std::array<Summary,segments> stats{};WorkspaceIdentity id{"resolved-result-reuse-v1",1,"instance-owned"};
  Workspace(Impl& p,std::unique_ptr<StageWorkspace> i,std::unique_ptr<StageWorkspace> s,bool e):owner(p),inner(std::move(i)),sam(std::move(s)),eligible(e){}
  ~Workspace()override{std::lock_guard lock(owner.mutex);for(unsigned i=0;i<segments;++i)owner.totals[i].add(stats[i]);--owner.workers;}
  const WorkspaceIdentity& identity()const noexcept override{return id;}void reset()noexcept override{inner->reset();if(sam)sam->reset();}
 };
 Impl(std::shared_ptr<const ISingleReadPipeline> i,ReferenceLease r,std::shared_ptr<const ISingleSamProjector> p,SinglePipelineConfig c,ResolvedReuseConfig o):inner(std::move(i)),reference(std::move(r)),projector(std::move(p)),config(std::move(c)),options(std::move(o)),table(options.table){
  if(!inner||!reference||!projector||options.mode==ResolvedReuseMode::Off)throw std::invalid_argument("invalid resolved wrapper binding");
  // Includes 128KiB/worker reserved for bounded decoded value, postprocessing
  // effects, a second small SAM workspace, RNG snapshot and allocator slack.
  if(table.allocatedBytes()+sizeof(Impl)+32*(sizeof(Workspace)+(128ULL<<10))>512ULL*1024*1024)throw std::runtime_error("resolved fixed 512MiB budget exceeded");
  std::clog<<"resolved_reuse table_bytes="<<table.allocatedBytes()<<" metadata_bytes="<<sizeof(Impl)<<" worker_fixed_bytes="<<sizeof(Workspace)<<" worker_dynamic_reserve=131072 max_workers=32 init_seconds="<<table.initializationSeconds()<<'\n';binding_init_seconds=std::chrono::duration<double>(Clock::now()-construction_start).count();
 }
 void saveMismatch(const PreparedSingleRead& read,std::span<const std::byte> cached,const SingleReadComputation& fresh)const{
  std::lock_guard lock(mutex);if(mismatch)return;mismatch=true;if(options.mismatch_file.empty())return;std::ofstream o(options.mismatch_file);o<<"fragment "<<read.original.id.file_group<<' '<<read.original.id.ordinal<<"\nname "<<read.output_name<<"\nsequence "<<read.original.mate.sequence<<"\nquality "<<read.quality_for_output<<"\ncached ";for(auto x:cached)o<<std::hex<<std::setw(2)<<std::setfill('0')<<std::to_integer<unsigned>(x);o<<std::dec<<"\nfresh_candidates "<<fresh.candidates.candidates.size()<<" selected "<<fresh.selection.ordered.size()<<'\n';
 }
 template<bool Shadow>Result<FragmentEffects> compute(PreparedSingleRead&& read,Workspace& w,LegacyRandomState& random)const{
  const auto whole_start=Shadow?Clock::now():Clock::time_point{};
  auto& s=w.stats[std::min<std::uint64_t>(read.original.id.ordinal/8000000,segments-1)];++s.counts[Reads];
  struct Whole {Summary& s;Clock::time_point t{};Whole(Summary& x,Clock::time_point start):s(x),t(start){}~Whole(){if constexpr(Shadow)s.times[WholeTime]+=ns(t);}} whole(s,whole_start);
  auto t=Shadow?Clock::now():Clock::time_point{};resolved_detail::Key key;const bool eligible=w.eligible&&resolved_detail::prepareKey(read.mapping.view(),key);if constexpr(Shadow)s.times[KeyTime]+=ns(t);
  std::size_t size=0;resolved_detail::TableEvent event;if(eligible){if constexpr(Shadow)t=Clock::now();size=table.lookup(key,w.bytes,event,Shadow);if constexpr(Shadow)s.times[LookupTime]+=ns(t);s.event(event);}else ++s.counts[Ineligible];
  if(size){++s.counts[Hits];if constexpr(!Shadow){auto& value=w.restored;if(!resolved_detail::decode(std::span(w.bytes).first(size),value)||value.candidates.generation.value!=reference->view().generation.value)return error(read.original.id,"resolved cache decode/reference failure");w.sam->reset();return finalizeSingle(read,value.candidates,value.selection,value.decision,reference->view(),config,*projector,*w.sam);}}
  // The only mandatory ordinary-mode clock: fixed fresh-cost admission.
  std::optional<LegacyRandomState> before;if constexpr(Shadow)if(size){t=Clock::now();before.emplace(random);s.times[VerifyTime]+=ns(t);}
  t=Clock::now();auto result=inner->traceSingle(std::move(read),*w.inner,random);const auto fresh_ns=ns(t);if constexpr(Shadow){s.times[FreshTime]+=fresh_ns;if(size){s.times[HitFreshTime]+=fresh_ns;s.fresh_by_category[Hits]+=fresh_ns;}}
  if(auto* failure=std::get_if<Failure>(&result)){++s.counts[Failed];return *failure;}
  auto& fresh=std::get<SingleReadComputation>(result);
  auto releaseFresh=[&](bool hit){
   auto output=std::move(fresh.effects);
   if constexpr(Shadow){auto cleanup=Clock::now();fresh.candidates=CandidateSet{};fresh.selection=SelectionResult{};const auto candidate_ns=ns(cleanup);s.times[BaselineCandidateReleaseTime]+=candidate_ns;if(hit)s.times[HitCandidateReleaseTime]+=candidate_ns;
    cleanup=Clock::now();result=Failure{};s.times[CommonReadReleaseTime]+=ns(cleanup);}
   return output;
  };
  if constexpr(Shadow){const auto count=fresh.candidates.candidates.size();++s.original_candidates[count==0?0:count<=10?1:count<=100?2:count<=1000?3:4];++s.selected[std::min<std::size_t>(fresh.selection.ordered.size(),11)];}
  if constexpr(Shadow)if(size){
   t=Clock::now();auto& value=w.restored;if(!resolved_detail::decode(std::span(w.bytes).first(size),value)||value.candidates.generation.value!=reference->view().generation.value)return error(fresh.read.original.id,"resolved shadow decode/reference failure");s.times[DecodeTime]+=ns(t);
   t=Clock::now();w.sam->reset();auto restored=finalizeSingle(fresh.read,value.candidates,value.selection,value.decision,reference->view(),config,*projector,*w.sam);s.times[FinalizeTime]+=ns(t);
   t=Clock::now();const auto* effects=std::get_if<FragmentEffects>(&restored);const bool equal=effects&&resolved_detail::equalEffects(*effects,fresh.effects)&&random.engine==before->engine&&random.uniform_0_1.param()==before->uniform_0_1.param();s.times[VerifyTime]+=ns(t);
   if(!equal){saveMismatch(fresh.read,std::span(w.bytes).first(size),fresh);return error(fresh.read.original.id,"resolved shadow effects/RNG mismatch");}
   // The extra restored effects exist only for the oracle. Original baseline
   // candidate/selection release is measured separately and is saved on hit;
   // input-read release is common to baseline/on and cancels from net work.
   t=Clock::now();restored=Failure{};s.times[ShadowCleanupTime]+=ns(t);return releaseFresh(true);
  }
  if constexpr(Shadow)t=Clock::now();
  Count category=Ineligible;
  if(eligible){if(fresh_ns<admission_ns){++s.counts[Cheap];category=Cheap;}else{
   const auto value=resolved_detail::encode(fresh.candidates,fresh.selection,fresh.filter,w.bytes);
   if(value.reason==resolved_detail::EncodeReason::Invalid)return error(fresh.read.original.id,"resolved fresh value references inconsistent");
   if(value.reason!=resolved_detail::EncodeReason::Success){category=value.reason==resolved_detail::EncodeReason::Diagnostics?Diagnostics:ValueLimit;++s.counts[category];}
   else{category=Inserted;unsigned bucket=0;for(auto n=value.size;n>1;n>>=1)++bucket;++s.encoded_sizes[std::min(bucket,15u)];event={};table.insert(key,std::span(w.bytes).first(value.size),event,Shadow);s.event(event);}
  }}
  if constexpr(Shadow){s.times[AdmissionTime]+=ns(t);s.fresh_by_category[category]+=fresh_ns;}
  if constexpr(Shadow)return releaseFresh(false);
  else return std::move(fresh.effects);
 }
};
ResolvedReusePipeline::ResolvedReusePipeline(std::shared_ptr<const ISingleReadPipeline> i,ReferenceLease r,std::shared_ptr<const ISingleSamProjector> p,SinglePipelineConfig c,ResolvedReuseConfig o):impl_(std::make_unique<Impl>(std::move(i),std::move(r),std::move(p),std::move(c),std::move(o))){}
ResolvedReusePipeline::~ResolvedReusePipeline()=default;
std::string_view ResolvedReusePipeline::backendId()const noexcept{return "resolved-result-reuse-v1";}
Result<std::unique_ptr<StageWorkspace>> ResolvedReusePipeline::createWorkspace(const WorkspaceBudget& b)const{
 auto& p=*impl_;auto inner=p.inner->createWorkspace(b);if(auto* e=std::get_if<Failure>(&inner))return *e;const auto init_start=Clock::now();const bool eligible=b.scratch_bytes_max==UINT64_MAX&&b.hit_page_size==128;std::unique_ptr<StageWorkspace> sam;
 if(eligible){auto got=p.projector->createWorkspace(p.config.sam,p.config.limits,b);if(auto* e=std::get_if<Failure>(&got))return *e;sam=std::get<std::unique_ptr<StageWorkspace>>(std::move(got));}
 std::lock_guard lock(p.mutex);if(p.workers>=32)return Failure{ErrorKind::Capacity,Stage::Plan,{},1,"resolved wrapper supports at most 32 simultaneous workers"};auto out=std::make_unique<Impl::Workspace>(p,std::get<std::unique_ptr<StageWorkspace>>(std::move(inner)),std::move(sam),eligible);++p.workers;p.peak_workers=std::max(p.peak_workers,p.workers);p.workspace_init_ns_sum+=ns(init_start);return std::unique_ptr<StageWorkspace>(std::move(out));
}
Result<FragmentEffects> ResolvedReusePipeline::computeSingle(PreparedSingleRead&& r,StageWorkspace& w,LegacyRandomState& rng)const{auto& state=static_cast<Impl::Workspace&>(w);return impl_->options.mode==ResolvedReuseMode::Shadow?impl_->compute<true>(std::move(r),state,rng):impl_->compute<false>(std::move(r),state,rng);}
Result<SingleReadComputation> ResolvedReusePipeline::traceSingle(PreparedSingleRead&& r,StageWorkspace& w,LegacyRandomState& rng)const{return impl_->inner->traceSingle(std::move(r),*static_cast<Impl::Workspace&>(w).inner,rng);}
void ResolvedReusePipeline::writeReport(std::ostream& o)const{const auto& p=*impl_;std::lock_guard lock(p.mutex);Summary all;for(const auto& s:p.totals)all.add(s);o<<std::setprecision(17)<<"{\"mode\":\""<<(p.options.mode==ResolvedReuseMode::Shadow?"shadow":"on")<<"\",\"admission_ns\":32000,\"table_allocated_bytes\":"<<p.table.allocatedBytes()<<",\"metadata_bytes\":"<<sizeof(Impl)<<",\"worker_fixed_bytes\":"<<sizeof(Impl::Workspace)<<",\"worker_dynamic_reserve_bytes\":131072,\"accounted_budget_bytes\":"<<p.table.allocatedBytes()+sizeof(Impl)+32*(sizeof(Impl::Workspace)+(128ULL<<10))<<",\"initialization_seconds\":"<<p.table.initializationSeconds()<<",\"binding_initialization_seconds\":"<<p.binding_init_seconds<<",\"extra_workspace_initialization_ns_sum\":"<<p.workspace_init_ns_sum<<",\"peak_workers\":"<<p.peak_workers<<",\"mismatch\":"<<(p.mismatch?"true":"false")<<",\"total\":";summary(o,all);o<<",\"segments\":[";bool first=true;for(unsigned i=0;i<segments;++i){if(!p.totals[i].counts[Reads])continue;if(!first)o<<',';first=false;o<<"{\"ordinal_begin\":"<<std::uint64_t(i)*8000000<<",\"ordinal_end_exclusive\":"<<std::uint64_t(i+1)*8000000<<",\"summary\":";summary(o,p.totals[i]);o<<'}';}o<<"]}\n";}
ResolvedReuseMode resolvedReuseModeFromEnvironment(){const auto* x=std::getenv("KRINON_RESOLVED_REUSE");const std::string_view s=x?x:"off";if(s=="off")return ResolvedReuseMode::Off;if(s=="on")return ResolvedReuseMode::On;if(s=="shadow")return ResolvedReuseMode::Shadow;throw std::runtime_error("KRINON_RESOLVED_REUSE must be off, on, or shadow");}
Result<std::shared_ptr<const ISingleReadPipeline>> bindResolvedReuse(std::shared_ptr<const ISingleReadPipeline> inner,ReferenceLease r,std::shared_ptr<const ISingleSamProjector> p,const SinglePipelineConfig& c,ResolvedReuseConfig options,bool audited){
 if(options.mode==ResolvedReuseMode::Off)return inner;if(!audited||!supported(c)){std::clog<<"resolved_reuse requested=enabled actual=off reason=unsupported_binding\n";return inner;}
 std::clog<<"resolved_reuse requested="<<(options.mode==ResolvedReuseMode::On?"on":"shadow")<<" actual=enabled fixed_admission_ns=32000\n";
 return std::shared_ptr<const ISingleReadPipeline>(std::make_shared<ResolvedReusePipeline>(std::move(inner),std::move(r),std::move(p),c,std::move(options)));
}
}
