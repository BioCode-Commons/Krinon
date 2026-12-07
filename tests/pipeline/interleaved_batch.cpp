#include "../../pipeline/single_end/interleaved_pipeline.hpp"
#include <malloc.h>
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
#include "../../seed_search/interleaved_diagnostic.hpp"
#include <mutex>
#endif
#include <gnu/libc-version.h>
#include "../../pipeline/single_end/interleaved_mapper.hpp"
#define main old_pair_fixture_main
#include "anchor_pair.cpp"
#undef main
namespace {
std::string effectsText(const FragmentEffects& e){
 std::ostringstream s;s<<samText(checked(encodeSam(e.fragment,e.output)).sam);
 s<<"J"<<e.junctions.fragment.file_group<<','<<e.junctions.fragment.ordinal;for(const auto& j:e.junctions.ordered)s<<';'<<j.key.start.value<<','<<j.key.gap<<','<<int(j.strand)<<','<<int(j.motif)<<','<<int(j.annotation)<<','<<j.overhang<<','<<j.unique_fragment;
 const auto& x=e.statistics;s<<"T"<<x.reads<<','<<x.read_bases<<','<<x.mapped_unique<<','<<x.mapped_multiple<<','<<x.mapped_bases<<','<<x.mismatches<<','<<x.insertion_count<<','<<x.deletion_count<<','<<x.insertion_bases<<','<<x.deletion_bases<<','<<x.mapped_portion<<','<<x.annotated_splices<<','<<x.unmapped_other<<','<<x.unmapped_short<<','<<x.unmapped_mismatch<<','<<x.unmapped_multi<<','<<x.unmapped_all;for(auto v:x.splices_by_motif)s<<','<<v;
 s<<"D"<<e.output.disposition.mate_mapped[0]<<e.output.disposition.mate_mapped[1]<<','<<e.output.disposition.legacy_unmap_type_after_output<<','<<e.output.disposition.count_as_unmapped_all;for(const auto& u:e.output.unmapped)s<<"U"<<int(u.mate)<<':'<<u.encoded_record;for(const auto& q:e.quality.by_mate){s<<"Q";for(const auto& v:q)s<<int(v.value)<<','<<v.count<<';';}return s.str();
}
struct Pipelines {
 std::shared_ptr<const ISingleReadPipeline> old,interleaved;
 std::shared_ptr<const ISingleCandidateMapper> mapper;
 SingleKernelBundle bundle;SinglePipelineConfig config;
};
Pipelines pipelines(const Fixture& f,SelectionConfig selection=defaultStarSelectionConfig(),bool expect_four=true,bool legacy_stitch=false){
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::BackendNative,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<KrinonSeedSearch>(f.index,f.ref,f.ext,plan->compatibility_policy),"krinon-seed-v1");auto window=checked(makeKrinonWindowBuilder(f.ref));auto stitch=checked(legacy_stitch?makeKrinonSingleStitcher(f.ref):testedKrinonStitcher(f.ref));const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);
 SingleCandidateMappingConfig c{{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0},defaultStarSingleStitchConfig(),defaultStarScoreConfig(),{650,1024,20,10000,255}};
 auto mapper=checked(makeAnchorPairMapper(f.ref,finder,window,stitch,c,selection,true));SingleKernelBundle bundle{mapper,makeStarAlignmentSelector(),makeStarSingleSamProjector()};SinglePipelineConfig config{selection,defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),c.stitch,c.limits};auto old=checked(composeSinglePipeline(f.ref,bundle,config));auto inter=checked(bindInterleavedSinglePipeline(f.ref,bundle,config,old,SeInterleaveMode::Four,true));require((inter->backendId()=="interleaved-se-4-v1")==expect_four,"actual test binding");return {old,inter,mapper,bundle,config};
}
RawFragment raw(std::string q,unsigned n,std::string name=""){if(name.empty())name="@read"+std::to_string(n);RawFragment r{};r.id={0,n};r.layout=Layout::SE;r.format=FastxFormat::Fastq;r.mates[0]=RawMate{std::move(name),q,std::string(q.size(),'I'),{}};return r;}
std::vector<std::string> mixed(const Fixture& f){std::mt19937 random(22);std::string slow(255,'A');for(auto& c:slow)c="ACGT"[random()%4];std::vector<std::string> q{slow};for(unsigned i=0;i<30;++i)q.push_back(f.text.substr(700,90));q.push_back(f.negative);q.push_back(rc(f.negative));q.push_back(mutate(f.text.substr(700,90),{60}));q.push_back(mutate(rc(f.text.substr(700,90)),{60,70}));q.push_back(std::string(90,'N'));q.push_back(f.text.substr(3895,50));q.push_back(bases(f.ref->synthetic().first(32)));return q;}
struct Collected {std::vector<std::string> values;std::size_t maximum_effect=0;};
Status collect(void* p,FragmentEffects&& effects){auto& out=*static_cast<Collected*>(p);out.maximum_effect=std::max(out.maximum_effect,interleavedEffectsBytes(effects));out.values.push_back(effectsText(effects));return std::monostate{};}
void batchOracle(const Fixture& f){
 auto p=pipelines(f);
#if defined(KRINON_TEST_COMPACT) || defined(KRINON_TEST_DIRECT)
 auto comparison=pipelines(f,defaultStarSelectionConfig(),true,true);
#else
 auto comparison=p;
#endif
auto w=checked(p.interleaved->createWorkspace({UINT64_MAX,128}));auto oldw=checked(comparison.old->createWorkspace({UINT64_MAX,128}));const auto* batch=dynamic_cast<const IInterleavedSinglePipeline*>(p.interleaved.get());require(batch,"batch interface");
 auto v1=checked(bindInterleavedSinglePipelineWithSchedule(f.ref,p.bundle,p.config,p.old,SeInterleaveMode::Four,true,InterleavedSchedule::StageV1));auto v1w=checked(v1->createWorkspace({UINT64_MAX,128}));LegacyRandomState v1rng{std::mt19937(777),{}};
 auto q=mixed(f);LegacyRandomState rng{std::mt19937(777),{}},oldrng=rng;std::atomic<bool> cancelled=false;std::size_t max_effect=0;
 for(unsigned round=0;round<5;++round){ReadBatch input{{round},{}};std::vector<std::string> expected;const auto count=round==0?q.size():round-1;
  for(unsigned i=0;i<count;++i){input.fragments.push_back(raw(q[i],i));auto r=prepareSingleFastq("@read"+std::to_string(i),q[i],std::string(q[i].size(),'I'),i);expected.push_back(effectsText(checked(comparison.old->computeSingle(std::move(r),*oldw,oldrng))));}
  auto v1input=input;Collected v1out;InterleavedBatchAudit v1audit;okay(dynamic_cast<const IInterleavedSinglePipeline*>(v1.get())->computeBatch(v1input,*v1w,v1rng,&v1out,collect,cancelled,&v1audit));
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
  auto aggregate_input=input;LegacyRandomState aggregate_rng=rng;
#endif
  Collected out;InterleavedBatchAudit audit;okay(batch->computeBatch(input,*w,rng,&out,collect,cancelled,&audit));require(v1out.values==out.values&&v1rng.engine==rng.engine&&v1rng.uniform_0_1.param()==rng.uniform_0_1.param(),"StageV1/ProgressV2 same interface complete effects/RNG");require(v1audit.completion_order==audit.completion_order,"StageV1/ProgressV2 exact completion order");require(audit.management_passes<=count+1&&(!count||audit.management_passes>0),"V2 management bounded by completed reads, not probes; default truly V2");require(out.values==expected,"full ordered SAM/SJ/Stats/Quality/disposition");require(rng.engine==oldrng.engine&&rng.uniform_0_1.param()==oldrng.uniform_0_1.param(),"complete RNG unchanged");max_effect=std::max(max_effect,out.maximum_effect);
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
  require(audit.successful(count),"diagnostic successful time/count domains");
  InterleavedBatchAudit aggregate;aggregate.aggregate_only=true;Collected aggregate_out;
  okay(batch->computeBatch(aggregate_input,*w,aggregate_rng,&aggregate_out,collect,cancelled,&aggregate));
  require(aggregate.successful(count)&&aggregate.completion_order.capacity()==0,"aggregate never allocates trace");
  require(aggregate_out.values==out.values&&aggregate_rng.engine==rng.engine&&aggregate_rng.uniform_0_1.param()==rng.uniform_0_1.param(),"aggregate complete effects/RNG equal traced run");
  require(aggregate.normal_steps==audit.normal_steps&&aggregate.backpressure_steps==audit.backpressure_steps&&aggregate.whole_reads==audit.whole_reads&&aggregate.pair_reads==audit.pair_reads&&aggregate.regular_reads==audit.regular_reads&&aggregate.callback_attempts==audit.callback_attempts,"aggregate steps and read classes exactly match trace");
  if(round==0){require(audit.whole_reads>0&&audit.pair_reads>0&&audit.management_passes==39,"diagnostic genuine whole/pair and unchanged management39");std::cout<<"diagnostic B="<<audit.batch_ns<<" P="<<(audit.normal_ns+audit.pinned_ns)<<" Cb="<<(audit.callback_normal_ns+audit.callback_pinned_ns)<<" C="<<audit.completion_ns<<" F="<<audit.scalar_ns<<" whole="<<audit.whole_reads<<" pair="<<audit.pair_reads<<" regular="<<audit.regular_reads<<" callbacks="<<audit.callback_attempts<<" clocks="<<audit.clockReads()<<" audit_bytes="<<sizeof(audit)<<" trace_capacity="<<audit.completion_order.capacity()<<" aggregate_capacity="<<aggregate.completion_order.capacity()<<'\n';}
#endif
  if(round==0){require(audit.maximum_active==4&&audit.maximum_ready==16&&audit.backpressure_steps>0&&audit.refilled>=20,"four active lanes dynamic refill and 16-slot backpressure");require(audit.completion_order.front()!=0,"slow first actually completes out of order");std::cout<<"dynamic admitted="<<audit.admitted<<" completed="<<audit.completed<<" refilled="<<audit.refilled<<" ready="<<audit.maximum_ready<<" pressure="<<audit.backpressure_steps<<" management="<<audit.management_passes<<'\n';}
 }
 // Large raw/name and nondefault workspace drain through the shared scalar stage.
 for(unsigned kind=0;kind<3;++kind){ReadBatch input{{9},{}};input.fragments.push_back(raw(q[0],0));input.fragments.push_back(raw(kind==0?f.text.substr(700,300):q[1],1,kind==1?"@"+std::string(1500,'n'):"@read1"));input.fragments.push_back(raw(q[2],2));auto original=input;auto ws=checked(p.interleaved->createWorkspace({kind==2?UINT64_MAX-1:UINT64_MAX,128}));auto ow=checked(comparison.old->createWorkspace({kind==2?UINT64_MAX-1:UINT64_MAX,128}));std::vector<std::string> expected;
  for(auto& r:original.fragments){auto& m=*r.mates[0];expected.push_back(effectsText(checked(comparison.old->computeSingle(prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),r.id.ordinal),*ow,oldrng))));}
  Collected out;InterleavedBatchAudit a;okay(batch->computeBatch(input,*ws,rng,&out,collect,cancelled,&a));require(out.values==expected&&a.scalar_fallbacks==(kind==2?3:1),"bounded raw/name/workspace scalar fallback");
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
  require(a.successful(3)&&a.scalar_ns>0&&a.scalar_scopes==(kind==2?3:1),"both scalar timing routes classified separately");
#endif
 }
 ReadBatch empty{{10},{}};Collected none;cancelled=true;require(std::holds_alternative<Failure>(batch->computeBatch(empty,*w,rng,&none,collect,cancelled))||none.values.empty(),"empty cancellation");cancelled=false;
 std::cout<<"batch oracle observed maximum owned effect bytes="<<max_effect<<" passed\n";
}
void mapperOracle22(const Fixture& f){auto p=pipelines(f);const auto* mapper=dynamic_cast<const InterleavedCandidateMapper*>(p.mapper.get());auto w=checked(p.mapper->createWorkspace({UINT64_MAX,128}));auto ow=checked(p.mapper->createWorkspace({UINT64_MAX,128}));auto lane=checked(mapper->createLane(*w));unsigned n=0,pair_accept=0;for(const auto& q:mixed(f)){auto r=prepareSingleFastq("@candidates",q,std::string(q.size(),'I'),n++);CandidateSet old,now;okay(p.mapper->mapSingle(r.mapping,*ow,old));okay(mapper->startLane(r.mapping,*w,*lane));while(!lane->search->advance()){}okay(mapper->finishLane(*w,*lane,now));pair_accept+=lane->audit.probe.accepted;require(!lane->audit.probe.profile&&!lane->audit.probe.whole.profile,"actual interleaved fast path keeps profile false");require(candidateSnapshot(old)==candidateSnapshot(now),"all ordered candidate fields");lane->clear();}require(pair_accept>0,"mixed fixture actually accepts pair before immediate finish");std::cout<<"all candidate fields oracle mixed_pair_accept="<<pair_accept<<" passed\n";}
void memoryOracle(){
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
 // Full audit on each runtime worker, all four local timer objects conservatively
 // counted together, returned Status, eight pointer and eight scalar temporaries.
 constexpr auto diagnostic_worker=sizeof(InterleavedBatchAudit)+sizeof(Status)+4*sizeof(InterleavedDiagnosticTimer)+8*sizeof(void*)+8*sizeof(std::uint64_t);
 // One shared empty-trace summary/mutex/counter and both possible closure copies;
 // count the complete 48B closures, not just their delta from the old callback.
 constexpr auto diagnostic_shared=sizeof(InterleavedBatchAudit)+sizeof(std::mutex)+sizeof(std::uint64_t)+2*(sizeof(std::shared_ptr<const ISingleReadPipeline>)+4*sizeof(void*));
 static_assert(32*diagnostic_worker+diagnostic_shared<=65536);
 const auto base_budget=interleavedObjectBudget();
 require(base_budget.worker()+diagnostic_worker<=2097152&&32*(base_budget.worker()+diagnostic_worker)+base_budget.shared+diagnostic_shared<=67108864,"diagnostic finite additions fit original object budget");
 std::cout<<"diagnostic_objects audit="<<sizeof(InterleavedBatchAudit)<<" timer="<<sizeof(InterleavedDiagnosticTimer)<<" status="<<sizeof(Status)<<" mutex="<<sizeof(std::mutex)<<" worker_add="<<diagnostic_worker<<" shared_add="<<diagnostic_shared<<" total_add="<<32*diagnostic_worker+diagnostic_shared<<" total32="<<32*(base_budget.worker()+diagnostic_worker)+base_budget.shared+diagnostic_shared<<'\n';
#endif

 FragmentEffects e{};
 for(unsigned i=0;i<10;++i){SamRecord r{};r.qname=std::string(1024,'n');r.rname=std::string(1024,'r');r.sequence=std::string(255,'A');r.quality=std::string(255,'I');r.rnext="*";for(unsigned j=0;j<60;++j)r.cigar.push_back({UINT64_MAX,'M'});for(unsigned j=0;j<4;++j)r.tags.push_back({{'N','H'},'i',"255"});e.output.records.push_back(std::move(r));}
 for(unsigned i=0;i<190;++i)e.junctions.ordered.push_back({});for(unsigned i=0;i<255;++i)e.quality.by_mate[0].push_back({static_cast<std::uint8_t>(i),1});
 const auto bytes=interleavedEffectsBytes(e);require(bytes<=65536,"worst default owned effect including capacities/alignment");
 const std::size_t seed_elements=1000*(sizeof(Seed)+sizeof(SuffixSeedPiece))+2*6*sizeof(SuffixSeedPrefix)+2*10*sizeof(SplitSegment);
 const auto budget=interleavedObjectBudget();const auto bound=budget.worker();require(bound<=2097152&&32*bound+budget.shared<=67108864,"controlled requested object budget including shared binding");std::cout<<"object_budget fixed="<<budget.fixed<<" seed="<<budget.seed_buffers<<" prepared="<<budget.prepared_buffers<<" metadata="<<budget.metadata<<" effects17="<<budget.effect_buffers<<" realloc="<<budget.reallocation<<" locals="<<budget.locals<<" messages="<<budget.messages<<" worker="<<bound<<" shared="<<budget.shared<<" total32="<<32*bound+budget.shared<<" scope=requested_capacity_not_RSS\n";
 std::cout<<"memory sizeof_seed="<<sizeof(Seed)<<" native="<<sizeof(SuffixSeedPiece)<<" effect="<<sizeof(FragmentEffects)<<" record="<<sizeof(SamRecord)<<" candidate_lane="<<sizeof(InterleavedCandidateLane)<<" prepared="<<sizeof(PreparedSingleRead)<<" seed_capacity_bytes="<<seed_elements<<" worst_effect="<<bytes<<" worker_limit="<<bound<<" total32="<<32*bound<<'\n';
}
// Test-only transparent fault adapter: every successful call and native search
// still executes the actual mapper. Failures are injected at named positions.
class FaultMapper final:public InterleavedCandidateMapper {
 std::shared_ptr<const ISingleCandidateMapper> owner_;const InterleavedCandidateMapper* native_;
 std::vector<std::uint64_t> failures_;bool at_start_;
 std::vector<std::uint64_t> exceptions_;unsigned boundary_;
 bool throwsAt(std::uint64_t n,unsigned b)const{return boundary_==b&&std::find(exceptions_.begin(),exceptions_.end(),n)!=exceptions_.end();}
 static Result<AnchorUniqueDecision> callbackException(void*,const AnchorUniqueHit&){throw std::runtime_error("injected callback exception");}
 bool fails(std::uint64_t n)const{return std::find(failures_.begin(),failures_.end(),n)!=failures_.end();}
 Failure fail(const MappingRead& r)const{return {ErrorKind::Index,Stage::Seed,r.fragment,1,"injected exact ordered failure"};}
public:
 mutable std::vector<const InterleavedCandidateLane*> lanes;
 FaultMapper(std::shared_ptr<const ISingleCandidateMapper> p,std::vector<std::uint64_t> f,bool start,std::vector<std::uint64_t> ex={},unsigned boundary=0):owner_(std::move(p)),native_(dynamic_cast<const InterleavedCandidateMapper*>(owner_.get())),failures_(std::move(f)),at_start_(start),exceptions_(std::move(ex)),boundary_(boundary){}
 bool interleavedMetadataBounded()const noexcept override{return native_->interleavedMetadataBounded();}
 std::string_view backendId()const noexcept override{return owner_->backendId();}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override{return owner_->createWorkspace(b);}
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& c)const override{if(fails(r.view().fragment.ordinal))return fail(r.view());return owner_->mapSingle(r,w,c);}
 Status mapMeasured(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& c,AnchorUniqueAudit& a)const override{return native_->mapMeasured(r,w,c,a);}
 Status mapShadow(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& c,CandidateSet& alt,AnchorUniqueAudit& a)const override{return native_->mapShadow(r,w,c,alt,a);}
 Status visitShadowWindows(StageWorkspace& w,FragmentId id,void* p,AnchorShadowWindowVisitor f)const override{return native_->visitShadowWindows(w,id,p,f);}
 Result<std::unique_ptr<InterleavedCandidateLane>> createLane(StageWorkspace& w)const override{auto result=native_->createLane(w);if(auto* lane=std::get_if<std::unique_ptr<InterleavedCandidateLane>>(&result))lanes.push_back(lane->get());return result;}
 Status startLane(const SingleMappingRead& r,StageWorkspace& w,InterleavedCandidateLane& lane)const override{if(throwsAt(r.view().fragment.ordinal,0))throw std::runtime_error("injected start exception");if(at_start_&&fails(r.view().fragment.ordinal))return fail(r.view());auto status=native_->startLane(r,w,lane);if(throwsAt(r.view().fragment.ordinal,2))lane.audit.probe.callback=callbackException;return status;}
 Status finishLane(StageWorkspace& w,InterleavedCandidateLane& lane,CandidateSet& out)const override{if(throwsAt(lane.read->view().fragment.ordinal,1))throw std::runtime_error("injected finish exception");if(!at_start_&&fails(lane.read->view().fragment.ordinal))return fail(lane.read->view());return native_->finishLane(w,lane,out);}
};
void failureOracle(const Fixture& f){
 auto p=pipelines(f);auto queries=mixed(f);std::atomic<bool> cancelled=false;
 for(bool start:{false,true})for(auto positions:{std::vector<std::uint64_t>{0,1},std::vector<std::uint64_t>{1,3},std::vector<std::uint64_t>{5}}){
  auto bundle=p.bundle;bundle.mapper=std::make_shared<FaultMapper>(p.mapper,positions,start);auto old=checked(composeSinglePipeline(f.ref,bundle,p.config));auto pipeline=checked(bindInterleavedSinglePipeline(f.ref,bundle,p.config,old,SeInterleaveMode::Four,true));auto w=checked(pipeline->createWorkspace({UINT64_MAX,128}));auto* batch=dynamic_cast<const IInterleavedSinglePipeline*>(pipeline.get());
  ReadBatch input{{0},{}};for(unsigned i=0;i<queries.size();++i)input.fragments.push_back(raw(queries[i],i));Collected out;LegacyRandomState rng{std::mt19937(777),{}};InterleavedBatchAudit audit;auto status=batch->computeBatch(input,*w,rng,&out,collect,cancelled,&audit);auto* failure=std::get_if<Failure>(&status);
  require(failure&&failure->fragment&&failure->fragment->ordinal==positions.front()&&failure->kind==ErrorKind::Index&&failure->message=="injected exact ordered failure","earliest failure preserved regardless completion order");require(out.values.size()==positions.front(),"no effects after failure");
  if(!start&&positions.front()==0)require(audit.completion_order.front()!=0,"later failure discovered before earlier failure");
  ReadBatch again{{1},{raw(queries[1],90)}};Collected recovered;okay(batch->computeBatch(again,*w,rng,&recovered,collect,cancelled));require(recovered.values.size()==1,"failed batch cleanup allows workspace reuse");
 }
 auto w=checked(p.interleaved->createWorkspace({UINT64_MAX,128}));auto* batch=dynamic_cast<const IInterleavedSinglePipeline*>(p.interleaved.get());ReadBatch input{{2},{}};for(unsigned i=0;i<queries.size();++i)input.fragments.push_back(raw(queries[i],i));
 struct Cancel {std::atomic<bool>& flag;unsigned count=0;};Cancel context{cancelled};const auto emit=[](void* p,FragmentEffects&&)->Status{auto& c=*static_cast<Cancel*>(p);if(++c.count==2)c.flag=true;return std::monostate{};};LegacyRandomState rng{std::mt19937(777),{}};
 require(std::holds_alternative<Failure>(batch->computeBatch(input,*w,rng,&context,emit,cancelled))&&context.count==2,"midbatch cancellation stops ordered emission and clears lanes");cancelled=false;ReadBatch again{{3},{raw(queries[1],91)}};Collected recovered;okay(batch->computeBatch(again,*w,rng,&recovered,collect,cancelled));require(recovered.values.size()==1,"cancelled workspace reusable");
 std::cout<<"ordered failures/start failures/cancellation cleanup passed\n";
}
void cancellationMatrix(const Fixture& f){
 auto p=pipelines(f);auto queries=mixed(f);auto* batch=dynamic_cast<const IInterleavedSinglePipeline*>(p.interleaved.get());
 const auto run=[&](const char* label,std::vector<std::string> qs,unsigned cancelAt,bool pre,bool scalar,unsigned consumerFailure){
  auto w=checked(p.interleaved->createWorkspace({scalar?UINT64_MAX-1:UINT64_MAX,128}));std::atomic<bool> cancelled=pre;
  ReadBatch input{{30},{}};for(unsigned i=0;i<qs.size();++i)input.fragments.push_back(raw(qs[i],i));
  struct Context{std::atomic<bool>& cancelled;unsigned at,kind,count=0;};Context context{cancelled,cancelAt,consumerFailure};
  const auto emit=[](void* p,FragmentEffects&& e)->Status{auto& c=*static_cast<Context*>(p);++c.count;if(c.count==c.at){c.cancelled=true;if(c.kind==1)return Failure{ErrorKind::Input,Stage::Project,e.fragment,7,"consumer original failure"};if(c.kind==2)throw std::runtime_error("consumer original exception");}return std::monostate{};};
  LegacyRandomState rng{std::mt19937(777),{}},saved=rng;InterleavedBatchAudit audit;Status status;bool threw=false;
  try{status=batch->computeBatch(input,*w,rng,&context,emit,cancelled,&audit);}catch(const std::runtime_error& e){threw=true;require(consumerFailure==2&&std::string(e.what())=="consumer original exception","consumer exception priority");}
  require(context.count==(pre?0:cancelAt),"exact cancelled emission count");
  if(consumerFailure==2)require(threw,"consumer exception propagated");else{auto* failure=std::get_if<Failure>(&status);require(failure,"cancel/failure not success");if(consumerFailure==1)require(failure->kind==ErrorKind::Input&&failure->stage==Stage::Project&&failure->fragment&&failure->fragment->ordinal==cancelAt-1&&failure->legacy_exit_code==7&&failure->message=="consumer original failure","consumer Failure priority");else require(failure->kind==ErrorKind::Internal&&failure->stage==Stage::Finish&&failure->message=="alignment cancelled","cancel identity");}
  if(std::string(label)=="last-flush")require(audit.completion_order.size()==2&&audit.completion_order.front()==1,"last flush actual out-of-order premise");
  if(pre)require(audit.admitted==0,"pre-cancel no admission");
  cancelled=false;ReadBatch again{{31},{raw(queries[1],100)}};Collected out;okay(batch->computeBatch(again,*w,rng,&out,collect,cancelled));auto oldw=checked(p.old->createWorkspace({scalar?UINT64_MAX-1:UINT64_MAX,128}));auto original=prepareSingleFastq("@read100",queries[1],std::string(queries[1].size(),'I'),100);const auto expected=effectsText(checked(p.old->computeSingle(std::move(original),*oldw,saved)));require(out.values==std::vector<std::string>{expected}&&rng.engine==saved.engine&&rng.uniform_0_1.param()==saved.uniform_0_1.param(),"termination workspace full effects/RNG reuse");
  std::cout<<"cancel case="<<label<<" emits="<<context.count<<" admitted="<<audit.admitted<<" returned="<<(threw?"exception":consumerFailure?"consumer-failure":"cancel")<<" reuse=pass\n";
 };
 run("pre-empty",{},0,true,false,0);run("pre-nonempty",queries,0,true,false,0);
 run("second-flush",queries,2,false,false,0);run("last-direct",{queries[1]},1,false,false,0);
 run("last-flush",{queries[0],queries[1]},2,false,false,0);
 run("scalar-barrier-last",{queries[1],f.text.substr(700,300)},2,false,false,0);
 run("scalar-budget-last",{queries[1],queries[2]},2,false,true,0);
 run("consumer-failure",queries,2,false,false,1);run("consumer-exception",queries,2,false,false,2);
}
void exceptionOrderOracle(const Fixture& f){
 auto p=pipelines(f);auto qs=mixed(f);std::atomic<bool> cancelled=false;
 // boundary0=start;1=finish;2=real coroutine callback;3=real prepare exception.
 for(unsigned scenario=0;scenario<5;++scenario){
  const bool earlierException=scenario==1;const auto errorPosition=earlierException?1u:0u;const auto exceptionPosition=earlierException?0u:1u;
  const unsigned boundary=scenario==0?0:scenario==1?1:scenario==2?2:scenario==3?3:1;
  auto faults=std::make_shared<FaultMapper>(p.mapper,std::vector<std::uint64_t>{errorPosition},false,boundary==3?std::vector<std::uint64_t>{}:std::vector<std::uint64_t>{exceptionPosition},boundary);
  auto bundle=p.bundle;bundle.mapper=faults;auto old=checked(composeSinglePipeline(f.ref,bundle,p.config));auto pipeline=checked(bindInterleavedSinglePipeline(f.ref,bundle,p.config,old,SeInterleaveMode::Four,true));auto w=checked(pipeline->createWorkspace({UINT64_MAX,128}));const auto* batch=dynamic_cast<const IInterleavedSinglePipeline*>(pipeline.get());
  ReadBatch input{{32},{}};for(unsigned i=0;i<8;++i)input.fragments.push_back(raw(qs[i],i));if(boundary==2)input.fragments[1]=raw(mutate(f.text.substr(700,90),{60}),1);if(boundary==3)input.fragments[1].mates[0]->header.clear();
  Collected out;LegacyRandomState rng{std::mt19937(777),{}};Status status;bool threw=false;try{status=batch->computeBatch(input,*w,rng,&out,collect,cancelled);}catch(const std::runtime_error& e){threw=true;require(earlierException&&std::string(e.what())=="injected finish exception","earlier original exception retained");}
  require(out.values.empty(),"no output past earliest read error");if(earlierException)require(threw,"earlier exception dominates later Failure");else{auto* failure=std::get_if<Failure>(&status);require(!threw&&failure&&failure->kind==ErrorKind::Index&&failure->stage==Stage::Seed&&failure->fragment&&failure->fragment->ordinal==0&&failure->message=="injected exact ordered failure","earlier Failure dominates later exception");}
  for(const auto* lane:faults->lanes)require(!lane->frame.active&&!lane->read&&!lane->shared&&!lane->mapper&&!lane->audit.probe.context&&!lane->audit.probe.callback,"exception clears frame and borrowed pointers");
  ReadBatch again{{33},{raw(qs[1],100)}};Collected recovered;okay(batch->computeBatch(again,*w,rng,&recovered,collect,cancelled));auto oldw=checked(p.old->createWorkspace({UINT64_MAX,128}));LegacyRandomState expectedRng{std::mt19937(777),{}};auto expectedRead=prepareSingleFastq("@read100",qs[1],std::string(qs[1].size(),'I'),100);const auto expected=effectsText(checked(p.old->computeSingle(std::move(expectedRead),*oldw,expectedRng)));require(recovered.values==std::vector<std::string>{expected}&&rng.engine==expectedRng.engine&&rng.uniform_0_1.param()==expectedRng.uniform_0_1.param(),"exception workspace full effects/RNG reusable");
  std::cout<<"exception-order scenario="<<scenario<<" boundary="<<boundary<<" earliest="<<(earlierException?"exception":"Failure")<<" reuse=pass\n";
 }
}

void leaseOracle(const Fixture& f){
 auto p=pipelines(f);const auto* mapper=dynamic_cast<const InterleavedCandidateMapper*>(p.mapper.get());SeedBatch retained;std::weak_ptr<const ISeedOccurrenceSource> weak;std::string expected;std::uint64_t source_id=0;
 const auto snapshot=[](const SeedBatch& batch){std::ostringstream s;const auto& id=batch.occurrences->identity();s<<id.source.value<<','<<id.fragment.file_group<<','<<id.fragment.ordinal<<','<<id.generation.value<<','<<id.reference_semantic_id;for(const auto& seed:batch.seeds){s<<"S"<<seed.occurrences.source.value<<','<<seed.occurrences.set.value;okay(batch.occurrences->visit(seed.occurrences,[&](const SeedHitView& h){s<<"H"<<h.chromosome.value<<','<<unsigned(h.orientation)<<','<<h.visit_ordinal;for(const auto& b:h.blocks)s<<"B"<<b.read_start.value<<','<<b.genome_start.value<<','<<b.length<<','<<unsigned(b.mate)<<','<<(b.junction?b.junction->value:UINT64_MAX);return true;}));}return s.str();};
 {auto w=checked(p.mapper->createWorkspace({UINT64_MAX,128}));auto lane=checked(mapper->createLane(*w));CandidateSet c;
 const auto run=[&](unsigned ordinal){auto read=prepareSingleFastq("@lease",f.negative,std::string(f.negative.size(),'I'),ordinal);okay(mapper->startLane(read.mapping,*w,*lane));while(!lane->search->advance()){}okay(mapper->finishLane(*w,*lane,c));lane->clear();};
 run(21);require(!lane->seeds.seeds.empty(),"lease fixture contains seeds");const auto* first=lane->seeds.occurrences.get();source_id=first->identity().source.value;run(22);require(lane->seeds.occurrences.get()==first&&first->identity().source.value!=source_id,"exclusive same-owner source reclaimed with new identity");
 retained=lane->seeds;weak=retained.occurrences;const auto& id=retained.occurrences->identity();source_id=id.source.value;require(id.fragment.ordinal==22&&id.generation.value==f.ref->view().generation.value&&id.reference_semantic_id==f.ref->semanticId(),"lease fragment/generation/reference owner");expected=snapshot(retained);
 // A different owner cannot reclaim the original unique publication. Retained
 // promotion also disables producer reclamation; this copy only drops itself.
 SeedOccurrenceLease wrong=retained.occurrences;require(!wrong.reclaim(&wrong)&&!weak.expired(),"wrong owner cannot reclaim retained source");
 for(unsigned i=0;i<3;++i){run(100+i);require(lane->seeds.occurrences.get()!=first&&lane->seeds.occurrences->identity().source.value!=source_id,"retained source never reused");require(snapshot(retained)==expected,"retained hits/order/metadata stable across reuse");}}
 require(snapshot(retained)==expected&&!weak.expired(),"full lease survives workspace destruction");retained={};require(weak.expired(),"last source reference releases owner");std::cout<<"lease owner/generation/fragment/visit_ordinal/all blocks/reclaim/last release passed\n";
}
void riskAndFallbackOracle(const Fixture& f){
 const auto dir=std::filesystem::temp_directory_path()/"krinon-interleaved-risk";auto secondary=buildSecondary(dir/"secondary",f.negative);auto twice=buildDouble(dir/"double",f.negative);auto multiple=buildReverseMultiplicity(dir/"multiple",f.negative);
 unsigned accepted=0,rejected=0,clipped=0,postcondition=0,multi=0,sj=0,m2=0;
 for(const auto* fixture:std::array<const Fixture*,4>{&f,&secondary,&twice,&multiple}){auto p=pipelines(*fixture);const auto* mapper=dynamic_cast<const InterleavedCandidateMapper*>(p.mapper.get());auto w=checked(p.mapper->createWorkspace({UINT64_MAX,128}));auto ow=checked(p.mapper->createWorkspace({UINT64_MAX,128}));auto lane=checked(mapper->createLane(*w));std::vector<std::string> queries{fixture->negative,rc(fixture->negative)};
 if(fixture==&f){queries.push_back(mutate(f.text.substr(700,90),{60}));queries.push_back(mutate(f.text.substr(700,90),{89}));queries.push_back(mutate(f.text.substr(700,255),{128}));queries.push_back(f.text.substr(3890,90));}
 ReadBatch reads{{0},{}};std::vector<std::string> effects;auto oldPipeline=checked(p.old->createWorkspace({UINT64_MAX,128}));auto newPipeline=checked(p.interleaved->createWorkspace({UINT64_MAX,128}));LegacyRandomState rng{std::mt19937(7),{}},oldrng=rng;std::atomic<bool> cancelled=false;
 for(unsigned i=0;i<queries.size();++i){auto read=prepareSingleFastq("@risk"+std::to_string(i),queries[i],std::string(queries[i].size(),'I'),i);CandidateSet expected,actual;AnchorUniqueAudit audit;okay(mapper->mapMeasured(read.mapping,*ow,expected,audit));okay(mapper->startLane(read.mapping,*w,*lane));while(!lane->search->advance()){}okay(mapper->finishLane(*w,*lane,actual));require(candidateSnapshot(actual)==candidateSnapshot(expected),"named risk exact CandidateSet");require(lane->audit.probe.reason==audit.probe.reason&&lane->audit.probe.accepted==audit.probe.accepted,"named risk actual branch");accepted+=audit.probe.accepted;rejected+=audit.probe.reason==AnchorUniqueReason::PairMatch;postcondition+=audit.probe.reason==AnchorUniqueReason::Postcondition;multi+=expected.candidates.size()>1;
 for(const auto& c:expected.candidates){clipped+=c.read_length<queries[i].size();sj+=!c.boundaries.empty();m2+=c.metrics.mismatches==2;}lane->clear();effects.push_back(effectsText(checked(p.old->computeSingle(std::move(read),*oldPipeline,oldrng))));reads.fragments.push_back(raw(queries[i],i,"@risk"+std::to_string(i)));}
 Collected got;okay(dynamic_cast<const IInterleavedSinglePipeline*>(p.interleaved.get())->computeBatch(reads,*newPipeline,rng,&got,collect,cancelled));require(got.values==effects&&rng.engine==oldrng.engine,"named risk full effects and RNG");}
 std::cout<<"named risk accepted="<<accepted<<" reverse_reject="<<rejected<<" clipped="<<clipped<<" postcondition="<<postcondition<<" multi="<<multi<<" junction="<<sj<<" m2="<<m2<<std::endl;
 require(accepted&&rejected&&clipped&&multi&&sj&&m2,"existing named risk branch coverage");
 auto p=pipelines(twice);for(unsigned kind=0;kind<8;++kind){auto c=p.config;bool eligible=true;switch(kind){case 0:c.select.outMultimapperOrder="Random";break;case 1:--c.limits.max_combined_read_length;break;case 2:c.stitch.force_end_extension[0]=true;break;case 3:c.filter.outFilterScoreMin=1;break;case 4:c.sam.outSAMmapqUnique=254;break;case 5:++c.sj.limitOutSJoneRead;break;case 6:c.sam.command_line_full="bounded-metadata-decline";break;case 7:eligible=false;break;}
 auto bundle=p.bundle;if(kind==0)bundle=pipelines(twice,c.select,false).bundle;auto original=checked(composeSinglePipeline(twice.ref,bundle,c));auto bound=checked(bindInterleavedSinglePipeline(twice.ref,bundle,c,original,SeInterleaveMode::Four,eligible));require(bound.get()==original.get(),"unsupported category actual original binding");auto a=checked(original->createWorkspace({UINT64_MAX,128})),b=checked(bound->createWorkspace({UINT64_MAX,128}));LegacyRandomState x{std::mt19937(7),{}},y=x;const auto initial=x.engine;
 const auto q=twice.negative;auto first=prepareSingleFastq("@fallback",q,std::string(q.size(),'I'),0),second=prepareSingleFastq("@fallback",q,std::string(q.size(),'I'),0);const auto ea=effectsText(checked(original->computeSingle(std::move(first),*a,x))),eb=effectsText(checked(bound->computeSingle(std::move(second),*b,y)));require(ea==eb&&x.engine==y.engine,"category fallback complete effects/RNG");if(kind==0)require(x.engine!=initial,"Random representative actually consumes RNG");}
 std::cout<<"eight binding categories complete effects/RNG, real Random draw passed\n";
}

void resourceSnapshot(){
 // This observes finite container requests and glibc retention. It does not
 // establish an arbitrary allocator-history or process-RSS upper bound.
 struct Bytes {std::size_t requested=0,usable=0,chunks=0,allocations=0;};
 const auto allocation=[](Bytes& b,const void* p,std::size_t n){if(!n)return;b.requested+=n;b.usable+=malloc_usable_size(const_cast<void*>(p));b.chunks+=(n+8+15)&~std::size_t(15);++b.allocations;};
 const auto string=[&](Bytes& b,const std::string& x){const auto p=reinterpret_cast<std::uintptr_t>(x.data()),o=reinterpret_cast<std::uintptr_t>(&x);if(p<o||p>=o+sizeof(x))allocation(b,x.data(),x.capacity()+1);};
 const auto vector=[&](Bytes& b,const auto& x){allocation(b,x.data(),x.capacity()*sizeof(x[0]));};
 const auto effectBytes=[&](const FragmentEffects& e){Bytes b;vector(b,e.output.records);vector(b,e.output.unmapped);vector(b,e.junctions.ordered);for(const auto& q:e.quality.by_mate)vector(b,q);for(const auto& x:e.output.records){string(b,x.qname);string(b,x.rname);string(b,x.rnext);string(b,x.sequence);string(b,x.quality);vector(b,x.cigar);vector(b,x.tags);for(const auto& tag:x.tags)string(b,tag.encoded_value);}return b;};
 const auto makeEffect=[](unsigned nameLength){FragmentEffects e{};for(unsigned n=0;n<10;++n){SamRecord x{};x.qname=std::string(nameLength,'q');x.rname=std::string(1024,'r');x.sequence=std::string(255,'A');x.quality=std::string(255,'I');x.rnext="*";for(unsigned i=0;i<60;++i)x.cigar.push_back({255,'M'});x.tags.reserve(4);for(unsigned i=0;i<4;++i)x.tags.push_back({{'N','H'},'i',"255"});e.output.records.push_back(std::move(x));}for(unsigned i=0;i<190;++i)e.junctions.ordered.push_back({});for(unsigned i=0;i<255;++i)e.quality.by_mate[0].push_back({static_cast<std::uint8_t>(i),1});return e;};
 const auto base=mallinfo2();
 std::array<SuffixSeedSearchResult,4> native;
 std::array<SeedBatch,4> publicSeeds;
 std::array<std::optional<PreparedSingleRead>,4> prepared;
 Bytes seed,prep;
 for(unsigned lane=0;lane<4;++lane){auto& n=native[lane];n.pieces.reserve(1000);n.splits.reserve(10);for(auto& p:n.prefixes)p.reserve(6);auto& pub=publicSeeds[lane];pub.seeds.reserve(1000);pub.splits.reserve(10);vector(seed,n.pieces);vector(seed,n.splits);for(const auto& p:n.prefixes)vector(seed,p);vector(seed,pub.seeds);vector(seed,pub.splits);
  std::string header(1024,'h'),sequence(255,'A'),quality(255,'I');header[0]='@';header.reserve(2048);sequence.reserve(512);quality.reserve(512);prepared[lane].emplace(prepareSingleFastq(std::move(header),std::move(sequence),std::move(quality),lane));const auto& p=*prepared[lane];string(prep,p.original.mate.header);string(prep,p.original.mate.sequence);string(prep,*p.original.mate.quality);string(prep,p.original.mate.header_extra);string(prep,p.output_name);string(prep,p.quality_for_output);vector(prep,p.mapping.view().mates);for(const auto& q:p.mapping.view().encoded)vector(prep,q);
 }
 auto worst=makeEffect(1024);auto mapped=effectBytes(worst);FragmentEffects unmapped{};SamRecord record{};record.qname=std::string(1024,'q');record.rname=record.rnext="*";record.sequence=std::string(255,'A');record.quality=std::string(255,'I');for(unsigned i=0;i<5;++i)record.tags.push_back({{'u','T'},'i',"255"});unmapped.output.records.push_back(std::move(record));for(unsigned i=0;i<255;++i)unmapped.quality.by_mate[0].push_back({static_cast<std::uint8_t>(i),1});auto unmap=effectBytes(unmapped);
 const auto objects=interleavedSeedObjectSizes(),pipeline=interleavedPipelineObjectSizes();
 const auto chunk=[](std::size_t n){return (n+8+15)&~std::size_t(15);};
 // Actual immutable delivery identifier is copied into Impl/source/public batch;
 // source also owns the 64-character reference SHA. No new resource control block.
 const std::string domain(star_seed_search_domain),semantic(64,'a');Bytes meta;for(unsigned i=0;i<3;++i)string(meta,domain);string(meta,semantic);
 const auto fixed=chunk(pipeline[0])+chunk(pipeline[1])+4*(sizeof(InterleavedCandidateLane)+80+chunk(objects[0])+chunk(objects[1])+chunk(objects[2]));
 // All 17 effects charged here; no baseline-current-effect subtraction. Inline
 // 16 slot effects are in BatchStorage; temporary #17 gets sizeof separately.
 const auto steady=fixed+seed.chunks+prep.chunks+4*meta.chunks+17*mapped.chunks+sizeof(FragmentEffects);
 const auto realloc_extra=8*sizeof(SamRecord)+32*sizeof(CigarOperation)+128*sizeof(JunctionObservation)+128*sizeof(QualityCount)+2*sizeof(SamAuxField)+5*16;
 const auto live_peak_model=steady+realloc_extra;
 std::array<std::optional<FragmentEffects>,16> ready;
 for(auto& e:ready)e.emplace(makeEffect(1024));const auto live16=mallinfo2();
 std::size_t peak_arena=live16.arena,peak_used=live16.uordblks;
 for(unsigned i=0;i<64;++i){auto next=makeEffect(1+(61*i)%1024);const auto sample=mallinfo2();peak_arena=std::max(peak_arena,sample.arena);peak_used=std::max(peak_used,sample.uordblks);ready[i%16]=std::move(next);}
 for(auto& e:ready)e.reset();worst={};unmapped={};for(auto& p:prepared)p.reset();for(auto& n:native)n={};for(auto& p:publicSeeds){p.seeds={};p.seeds.shrink_to_fit();p.splits={};p.splits.shrink_to_fit();}
 const auto freed=mallinfo2();
 std::cout<<"resource ABI glibc="<<gnu_get_libc_version()<<" ptr="<<sizeof(void*)<<" string="<<sizeof(std::string)<<" source="<<objects[0]<<" session="<<objects[1]<<" impl="<<objects[2]<<" workspace="<<pipeline[0]<<" batch="<<pipeline[1]<<" embedded_lane="<<pipeline[2]<<" candidate_lane="<<sizeof(InterleavedCandidateLane)<<" domain_length="<<domain.size()<<'\n';
 std::cout<<"resource four_seed requests="<<seed.requested<<" usable="<<seed.usable<<" chunks="<<seed.chunks<<" allocations="<<seed.allocations<<" four_prepared_requests="<<prep.requested<<" four_prepared_usable="<<prep.usable<<" four_prepared_chunks="<<prep.chunks<<" prepared_allocations="<<prep.allocations<<'\n';
 std::cout<<"resource mapped_requests="<<mapped.requested<<" mapped_usable="<<mapped.usable<<" mapped_chunks="<<mapped.chunks<<" mapped_allocations="<<mapped.allocations<<" unmapped_requests="<<unmap.requested<<" unmapped_usable="<<unmap.usable<<" unmapped_chunks="<<unmap.chunks<<" unmapped_allocations="<<unmap.allocations<<" per_lane_metadata_chunks="<<meta.chunks<<'\n';
 std::cout<<"resource model fixed_chunks="<<fixed<<" live_steady_17_effects="<<steady<<" conservative_realloc_extra="<<realloc_extra<<" live_peak_model="<<live_peak_model<<" remaining_to_2MiB="<<2097152-live_peak_model<<" model_excludes_allocator_free_retention=1\n";
 std::cout<<"resource allocator baseline_arena="<<base.arena<<" baseline_uord="<<base.uordblks<<" baseline_ford="<<base.fordblks<<" live16_arena="<<live16.arena<<" live16_uord="<<live16.uordblks<<" sampled_peak_arena="<<peak_arena<<" sampled_peak_uord="<<peak_used<<" freed_arena="<<freed.arena<<" freed_uord="<<freed.uordblks<<" freed_ford="<<freed.fordblks<<" NOT_a_universal_retained_bound=1\n";
}

}
int main(int argc,char** argv){try{if(argc==2&&std::string_view(argv[1])=="--resource-snapshot"){resourceSnapshot();return 0;}auto f=build(std::filesystem::temp_directory_path()/"krinon-interleaved-batch");memoryOracle();if(argc==2&&std::string_view(argv[1])=="--remaining"){exceptionOrderOracle(f);leaseOracle(f);riskAndFallbackOracle(f);return 0;}mapperOracle22(f);batchOracle(f);failureOracle(f);cancellationMatrix(f);exceptionOrderOracle(f);leaseOracle(f);riskAndFallbackOracle(f);std::cout<<"interleaved batch tests passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
