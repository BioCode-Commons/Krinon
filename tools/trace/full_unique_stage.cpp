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
using namespace krinon::star2711b;
namespace {
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point p){return std::chrono::duration<double>(Clock::now()-p).count();}
template<class T>T checked(Result<T> r){if(auto* e=std::get_if<Failure>(&r))throw std::runtime_error(e->message);return std::get<T>(std::move(r));}
struct Counts {std::uint64_t reads=0,hits=0,candidates=0,seed=0,window=0,stitch=0,mapper=0;
 void add(const Counts& c){reads+=c.reads;hits+=c.hits;candidates+=c.candidates;seed+=c.seed;window+=c.window;stitch+=c.stitch;mapper+=c.mapper;}};
struct Shared {std::mutex mutex;Counts counts;};
class Workspace final:public StageWorkspace {
 WorkspaceIdentity id_{"full-unique-stage",1,{}};Shared& shared_;
public:std::unique_ptr<StageWorkspace> inner;Counts counts;
 Workspace(std::unique_ptr<StageWorkspace> p,Shared& s):shared_(s),inner(std::move(p)){}
 const WorkspaceIdentity& identity()const noexcept override{return id_;}void reset()noexcept override{inner->reset();}
 ~Workspace(){std::lock_guard lock(shared_.mutex);shared_.counts.add(counts);}
};
class Adapter final:public ISingleCandidateMapper {
 std::shared_ptr<const FullUniqueMapper> mapper_;Shared& shared_;
public:Adapter(std::shared_ptr<const FullUniqueMapper> m,Shared& s):mapper_(std::move(m)),shared_(s){}
 std::string_view backendId()const noexcept override{return "full-unique-stage-adapter";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override{
 auto w=mapper_->createWorkspace(b);if(auto* e=std::get_if<Failure>(&w))return *e;
 return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(std::get<std::unique_ptr<StageWorkspace>>(std::move(w)),shared_));}
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& base,CandidateSet& out)const override{
 auto& w=static_cast<Workspace&>(base);FullUniqueAudit audit;const auto t=Clock::now();auto status=mapper_->mapMeasured(r,*w.inner,out,audit);
 w.counts.mapper+=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();++w.counts.reads;w.counts.hits+=bool(audit.probe.hit);w.counts.candidates+=out.candidates.size();w.counts.seed+=audit.seed_ns;w.counts.window+=audit.window_ns;w.counts.stitch+=audit.stitch_ns;return status;}
};
class Discard final:public IOutputSink {
public:Status begin(std::span<const std::byte>)override{return std::monostate{};}Status submit(OutputBatch&&)override{return std::monostate{};}
 bool concurrentWrites()const noexcept override{return true;}Status finish(std::span<const std::byte>,const WorkerStatistics&)override{return std::monostate{};}void cancel()noexcept override{}
};
}
int main(int argc,char** argv){try{
 if(argc!=6)throw std::runtime_error("usage: full-unique-stage GENOME FIXED_1M_FASTQ THREADS legacy|full-unique OUTPUT_JSON");
 const auto started=Clock::now();const std::filesystem::path directory=argv[1],reads=argv[2];const unsigned threads=std::stoul(argv[3]);const std::string mode=argv[4];
 if(threads<1||threads>32||(mode!="legacy"&&mode!="full-unique"))throw std::runtime_error("invalid fixed-stage mode/threads");
 auto reference=checked(loadGenomeReference(directory));const auto reference_seconds=elapsed(started);auto t=Clock::now();SuffixArrayIndexBackend backend({},false);auto index=checked(backend.load({"krinon-sa",directory/"index.sa",{}},reference));const auto index_seconds=elapsed(t);t=Clock::now();
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=checked(bindSeedBackend("krinon",directory,index,reference,plan));const auto seed_seconds=elapsed(t);t=Clock::now();auto window=checked(bindWindowBackend("krinon",reference));auto stitch=checked(bindSingleStitchBackend("krinon",reference));const auto bits=std::min<std::uint32_t>(16,reference->storage().chromosome_bin_bits);
 const WindowConfig wc{50,bits,reference->storage().chromosome_bin_bits-bits,(reference->storage().forward.size()+reference->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};const auto sc=defaultStarSingleStitchConfig();const CompatibilityLimits limits{650,1024,20,10000,255};const WorkspaceBudget budget{UINT64_MAX,128};
 auto mapper=std::dynamic_pointer_cast<const FullUniqueMapper>(checked(makeFullUniqueMapper(reference,finder,window,stitch,{wc,sc,defaultStarScoreConfig(),limits},defaultStarSelectionConfig(),true,mode=="legacy"?FullUniqueMode::Legacy:FullUniqueMode::Normal)));if(!mapper)throw std::runtime_error("fixed stage requires supported actual binding");
 Shared shared;const SinglePipelineConfig config{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),sc,limits};
 auto pipeline=checked(composeSinglePipeline(reference,{std::make_shared<Adapter>(mapper,shared),makeStarAlignmentSelector(),makeStarSingleSamProjector()},config));auto source=checked(fastqSourceBackend().open({Layout::SE,{{{reads,{}}}},{},{}}));Discard sink;
 auto header=checked(encodeSamHeader(*reference->view().metadata,config.sam,BaselineIdentity{"2.7.11b","full-unique-stage",{},{},{},{}}));const auto setup_seconds=elapsed(t),load_seconds=elapsed(started);t=Clock::now();
 auto aligned=checked(runParallelAlignment(*source,sink,header,config.sj,*reference->view().metadata,threads,1ULL<<20,
 [&]{return pipeline->createWorkspace(budget);},
 [&](RawFragment&& raw,StageWorkspace& w,LegacyRandomState& rng)->Result<FragmentEffects>{if(raw.id.ordinal>=1000000)return Failure{ErrorKind::Input,Stage::Input,raw.id,1,"stage limited to fixed 1M"};auto& m=*raw.mates[0];return pipeline->computeSingle(prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),raw.id.ordinal),w,rng);}));
 const auto mapping_seconds=elapsed(t);if(aligned.fragments!=1000000||shared.counts.reads!=1000000)throw std::runtime_error("fixed stage requires exactly 1M reads");const auto& c=shared.counts;
 std::ofstream report(argv[5]);report<<std::setprecision(17)<<"{\"mode\":\""<<mode<<"\",\"reference_seconds\":"<<reference_seconds<<",\"index_seconds\":"<<index_seconds<<",\"seed_bind_seconds\":"<<seed_seconds<<",\"setup_seconds\":"<<setup_seconds<<",\"load_seconds\":"<<load_seconds<<",\"mapping_wall_seconds\":"<<mapping_seconds<<",\"whole_seconds\":"<<elapsed(started)<<",\"reads\":"<<aligned.fragments<<",\"sam_records\":"<<aligned.sam_records<<",\"eligible\":"<<c.hits<<",\"candidates\":"<<c.candidates<<",\"seed_ns\":"<<c.seed<<",\"window_ns\":"<<c.window<<",\"stitch_ns\":"<<c.stitch<<",\"three_stage_ns\":"<<c.seed+c.window+c.stitch<<",\"mapper_ns\":"<<c.mapper<<"}\n";
 std::cout<<"mode="<<mode<<" reads="<<aligned.fragments<<" records="<<aligned.sam_records<<" hits="<<c.hits<<'\n';
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
