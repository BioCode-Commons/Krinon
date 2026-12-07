#include "../../runtime/mapping_backends.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/alignment_scheduler.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../pipeline/single_end/full_unique.hpp"
#include "../../pipeline/single_end/pipeline.hpp"
#include "../../selection/star_select.hpp"
#include "../../sam/star_single.hpp"
#include "../../splice_junction/star_junction.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <mutex>
#include <atomic>
#include <sstream>
using namespace krinon::star2711b;
namespace {
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point p){return std::chrono::duration<double>(Clock::now()-p).count();}
template<class T>T checked(Result<T> r){if(auto* e=std::get_if<Failure>(&r))throw std::runtime_error(e->message);return std::get<T>(std::move(r));}
void okay(Status r){checked(std::move(r));}
struct Capture {CandidateSet alternate;FullUniqueAudit audit;};
thread_local Capture* capture=nullptr;
class Adapter final:public ISingleCandidateMapper {
 std::shared_ptr<const FullUniqueMapper> mapper_;
public:explicit Adapter(std::shared_ptr<const FullUniqueMapper> m):mapper_(std::move(m)){}
 std::string_view backendId()const noexcept override{return "full-unique-shadow-adapter";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override{return mapper_->createWorkspace(b);}
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out)const override {
  if(!capture)return Failure{ErrorKind::Internal,Stage::Plan,r.view().fragment,1,"shadow capture not installed"};
  return mapper_->mapShadow(r,w,out,capture->alternate,capture->audit);
 }
};
struct Counts {std::uint64_t reads=0,eligible=0,forward=0,reverse=0,changed=0,seed=0,window=0,stitch=0,remaining=0,eligible_window=0,eligible_stitch=0,guard=0,dispatch=0,single=0;std::array<std::uint64_t,unsigned(FullUniqueReason::Count)> reasons{},reason_work{};
 void add(const Capture& c,bool differs){const auto& a=c.audit;++reads;eligible+=bool(a.probe.hit);changed+=differs;seed+=a.seed_ns;window+=a.window_ns;stitch+=a.stitch_ns;guard+=a.probe.guard_ns;dispatch+=a.dispatch_ns+a.probe.dispatch_ns;single+=a.single_ns;++reasons[unsigned(a.probe.reason)];reason_work[unsigned(a.probe.reason)]+=a.seed_ns+a.window_ns+a.stitch_ns;
 if(a.probe.hit){forward+=a.probe.hit->orientation==Orientation::Forward;reverse+=a.probe.hit->orientation==Orientation::Reverse;remaining+=a.probe.remaining_seed_ns;eligible_window+=a.window_ns;eligible_stitch+=a.stitch_ns;}}
 void merge(const Counts& a){reads+=a.reads;eligible+=a.eligible;forward+=a.forward;reverse+=a.reverse;changed+=a.changed;seed+=a.seed;window+=a.window;stitch+=a.stitch;remaining+=a.remaining;eligible_window+=a.eligible_window;eligible_stitch+=a.eligible_stitch;guard+=a.guard;dispatch+=a.dispatch;single+=a.single;for(unsigned i=0;i<reasons.size();++i){reasons[i]+=a.reasons[i];reason_work[i]+=a.reason_work[i];}}
};
void writeCounts(std::ostream& o,const Counts& c){o<<"{\"reads\":"<<c.reads<<",\"eligible\":"<<c.eligible<<",\"forward\":"<<c.forward<<",\"reverse\":"<<c.reverse<<",\"SAM_changed\":"<<c.changed<<",\"seed_ns\":"<<c.seed<<",\"window_ns\":"<<c.window<<",\"stitch_ns\":"<<c.stitch<<",\"hit_remaining_seed_ns\":"<<c.remaining<<",\"hit_window_ns\":"<<c.eligible_window<<",\"hit_stitch_ns\":"<<c.eligible_stitch<<",\"all_guard_ns\":"<<c.guard<<",\"all_dispatch_ns\":"<<c.dispatch<<",\"single_finish_ns\":"<<c.single<<",\"reasons\":{";for(unsigned i=0;i<c.reasons.size();++i){if(i)o<<',';o<<'"'<<fullUniqueReasonName(FullUniqueReason(i))<<"\":{\"reads\":"<<c.reasons[i]<<",\"fresh_ns\":"<<c.reason_work[i]<<'}';}o<<"}}";}
std::string quoted(std::string_view s){std::ostringstream o;o<<'"';for(unsigned char c:s){if(c=='"'||c=='\\')o<<'\\'<<c;else if(c<32)o<<"\\u00"<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(c)<<std::dec;else o<<c;}o<<'"';return o.str();}
void candidates(std::ostream& o,const CandidateSet& set){o<<"{\"best\":"<<(set.best?std::to_string(set.best->value):"null")<<",\"marker\":"<<set.markers.legacy_map_marker<<",\"early_stop\":"<<set.markers.normal_early_stop<<",\"candidates\":[";bool first=true;for(const auto& c:set.candidates){if(!first)o<<',';first=false;o<<"{\"id\":"<<c.id.value<<",\"window\":"<<c.window.value<<",\"chr\":"<<c.chromosome.value<<",\"orientation\":"<<unsigned(c.orientation)<<",\"score\":"<<c.metrics.score<<",\"matches\":"<<c.metrics.matches<<",\"mismatches\":"<<c.metrics.mismatches<<",\"unique_seeds\":"<<c.metrics.unique_seeds<<",\"anchor_seeds\":"<<c.metrics.anchor_seeds<<",\"blocks\":[";bool f=true;for(const auto& b:c.blocks){if(!f)o<<',';f=false;o<<'['<<b.read_start.value<<','<<b.genome_start.value<<','<<b.length<<','<<(b.sjdb?std::to_string(b.sjdb->value):"null")<<']';}o<<"],\"boundaries\":[";f=true;for(const auto& b:c.boundaries){if(!f)o<<',';f=false;o<<'['<<unsigned(b.kind)<<','<<unsigned(b.motif)<<','<<unsigned(b.annotation)<<','<<unsigned(b.strand)<<','<<b.shift_left<<','<<b.shift_right<<']';}o<<"]}";}o<<"]}";}
struct Shared {std::mutex mutex;Counts total;std::array<Counts,10> segments{};std::ofstream evidence;std::uint64_t evidence_bytes=0,evidence_records=0,evidence_dropped=0;std::atomic<bool> io_failed=false;explicit Shared(const std::filesystem::path& p):evidence(p){if(!evidence)throw std::runtime_error("cannot open evidence");}};
class Workspace final:public StageWorkspace {
 WorkspaceIdentity id_{"full-unique-shadow-worker",1,{}};IOutputSink& sink_;Shared& shared_;
public:
 std::unique_ptr<StageWorkspace> pipeline,sam;OutputBatch output;std::size_t bytes=0;Counts counts;std::array<Counts,10> segments{};
 Workspace(std::unique_ptr<StageWorkspace> p,std::unique_ptr<StageWorkspace> s,IOutputSink& sink,Shared& shared):sink_(sink),shared_(shared),pipeline(std::move(p)),sam(std::move(s)){output.fragments.reserve(256);}
 const WorkspaceIdentity& identity()const noexcept override{return id_;}void reset()noexcept override{}
 void flush(){if(output.fragments.empty())return;okay(sink_.submit(std::move(output)));output={};output.fragments.reserve(256);bytes=0;}
 ~Workspace(){try{flush();}catch(...){shared_.io_failed=true;}std::lock_guard lock(shared_.mutex);shared_.total.merge(counts);for(unsigned i=0;i<segments.size();++i)shared_.segments[i].merge(segments[i]);}
};
}
int main(int argc,char** argv){try{
 if(argc!=5)throw std::runtime_error("usage: full-unique-shadow GENOME FIXED_1M_FASTQ THREADS OUTPUT_DIRECTORY");
 const auto started=Clock::now();const std::filesystem::path directory=argv[1],reads=argv[2],out=argv[4];const unsigned threads=std::stoul(argv[3]);if(threads<1||threads>32)throw std::runtime_error("threads must be 1..32");std::filesystem::create_directories(out);
 auto reference=checked(loadGenomeReference(directory));const auto reference_seconds=elapsed(started);auto t=Clock::now();SuffixArrayIndexBackend backend({},false);auto index=checked(backend.load({"krinon-sa",directory/"index.sa",{}},reference));const auto index_seconds=elapsed(t);t=Clock::now();
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=checked(bindSeedBackend("krinon",directory,index,reference,plan));const auto seed_seconds=elapsed(t);t=Clock::now();auto window=checked(bindWindowBackend("krinon",reference));auto stitch=checked(bindSingleStitchBackend("krinon",reference));const auto bits=std::min<std::uint32_t>(16,reference->storage().chromosome_bin_bits);
 const WindowConfig wc{50,bits,reference->storage().chromosome_bin_bits-bits,(reference->storage().forward.size()+reference->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};const auto sc=defaultStarSingleStitchConfig();const CompatibilityLimits limits{650,1024,20,10000,255};const WorkspaceBudget budget{UINT64_MAX,128};
 auto mapper=std::dynamic_pointer_cast<const FullUniqueMapper>(checked(makeFullUniqueMapper(reference,finder,window,stitch,{wc,sc,defaultStarScoreConfig(),limits},defaultStarSelectionConfig(),true)));if(!mapper)throw std::runtime_error("fixed shadow requires supported actual binding");auto selector=makeStarAlignmentSelector();auto projector=makeStarSingleSamProjector();
 const SinglePipelineConfig config{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),sc,limits};auto pipeline=checked(composeSinglePipeline(reference,{std::make_shared<Adapter>(mapper),selector,projector},config));
 auto source=checked(fastqSourceBackend().open({Layout::SE,{{{reads,{}}}},{},{}}));auto baseline=checked(bufferedSamSinkBackend().open({out/"baseline.sam",{},{},{}}));auto strategy=checked(bufferedSamSinkBackend().open({out/"strategy.sam",{},{},{}}));auto header=checked(encodeSamHeader(*reference->view().metadata,config.sam,BaselineIdentity{"2.7.11b","full-unique-shadow",{},{},{},{}}));okay(strategy->begin(header));Shared shared(out/"candidate-evidence.jsonl");
 const auto setup_seconds=elapsed(t),load_seconds=elapsed(started);t=Clock::now();
 auto result=runParallelAlignment(*source,*baseline,header,config.sj,*reference->view().metadata,threads,1ULL<<20,
 [&]()->Result<std::unique_ptr<StageWorkspace>>{return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(checked(pipeline->createWorkspace(budget)),checked(projector->createWorkspace(config.sam,limits,budget)),*strategy,shared));},
 [&](RawFragment&& raw,StageWorkspace& base,LegacyRandomState& rng)->Result<FragmentEffects>{
  if(raw.id.ordinal>=1000000)return Failure{ErrorKind::Input,Stage::Input,raw.id,1,"shadow limited to fixed 1M"};
  auto& w=static_cast<Workspace&>(base);auto& m=*raw.mates[0];auto read=prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),raw.id.ordinal);Capture local;capture=&local;const auto before=rng;auto completed=pipeline->traceSingle(std::move(read),*w.pipeline,rng);capture=nullptr;auto done=checked(std::move(completed));
  if(!(rng.engine==before.engine)||rng.uniform_0_1.param()!=before.uniform_0_1.param())throw std::runtime_error("Old_2.4 unexpectedly consumed production RNG");
  EncodedFragment hypothetical;bool changed=false;
  if(local.audit.probe.hit){auto independent=before;SelectionResult selected;okay(selector->select(done.read.mapping.view(),local.alternate,config.select,independent,selected));if(!(independent.engine==before.engine))throw std::runtime_error("hypothetical consumed RNG");auto filter=checked(filterRead(done.read.mapping.view(),local.alternate,selected,config.filter));auto output=checked(projector->projectSingle(done.read,local.alternate,selected,filter,reference->view(),config.sam,config.select,config.stitch,*w.sam));hypothetical=checked(encodeSam(done.effects.fragment,output));const auto original=checked(encodeSam(done.effects.fragment,done.effects.output));changed=hypothetical.sam!=original.sam;
   if(changed && (done.candidates.candidates.size()>256 || [&]{std::size_t blocks=0;for(const auto& c:done.candidates.candidates)blocks+=c.blocks.size();return blocks>2048;}())) {std::lock_guard lock(shared.mutex);++shared.evidence_dropped;}
   else if(changed){std::ostringstream evidence;evidence<<"{\"ordinal\":"<<raw.id.ordinal<<",\"name\":"<<quoted(done.read.output_name)<<",\"sequence\":"<<quoted(done.read.original.mate.sequence)<<",\"quality\":"<<quoted(done.read.quality_for_output)<<",\"physical\":"<<local.audit.probe.hit->physical<<",\"baseline\":";candidates(evidence,done.candidates);evidence<<",\"strategy\":";candidates(evidence,local.alternate);evidence<<"}\n";const auto line=evidence.str();std::lock_guard lock(shared.mutex);if(shared.evidence_records<20000&&line.size()<=262144&&shared.evidence_bytes+line.size()<=64ULL*1024*1024){shared.evidence<<line;shared.evidence_bytes+=line.size();++shared.evidence_records;}else ++shared.evidence_dropped;}
  }else hypothetical=checked(encodeSam(done.effects.fragment,done.effects.output));
  w.counts.add(local,changed);w.segments[raw.id.ordinal/100000].add(local,changed);w.bytes+=hypothetical.sam.size();w.output.fragments.push_back(std::move(hypothetical));if(w.bytes>=65536)w.flush();return std::move(done.effects);
 });
 const auto mapping_seconds=elapsed(t);auto aligned=checked(std::move(result));if(shared.io_failed)throw std::runtime_error("shadow output flush failed");okay(strategy->finish({},WorkerStatistics{}));shared.evidence.close();if(aligned.fragments!=1000000)throw std::runtime_error("fixed shadow must contain exactly 1M reads");
 std::ofstream report(out/"profile.json");report<<std::setprecision(17)<<"{\"reference_seconds\":"<<reference_seconds<<",\"index_seconds\":"<<index_seconds<<",\"seed_bind_seconds\":"<<seed_seconds<<",\"setup_seconds\":"<<setup_seconds<<",\"load_seconds\":"<<load_seconds<<",\"mapping_wall_seconds\":"<<mapping_seconds<<",\"whole_seconds\":"<<elapsed(started)<<",\"baseline_records\":"<<aligned.sam_records<<",\"evidence_records\":"<<shared.evidence_records<<",\"evidence_bytes\":"<<shared.evidence_bytes<<",\"evidence_dropped\":"<<shared.evidence_dropped<<",\"total\":";writeCounts(report,shared.total);report<<",\"segments\":[";for(unsigned i=0;i<10;++i){if(i)report<<',';writeCounts(report,shared.segments[i]);}report<<"]}\n";std::cout<<"fragments="<<aligned.fragments<<" records="<<aligned.sam_records<<" eligible="<<shared.total.eligible<<" SAM_changed="<<shared.total.changed<<'\n';
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
