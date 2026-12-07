#include "../../runtime/mapping_backends.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/alignment_scheduler.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../pipeline/single_end/anchor_pair.hpp"
#include "../../pipeline/single_end/pipeline.hpp"
#include "../../stitching/flank_observer.hpp"
#include "../../selection/star_select.hpp"
#include "../../sam/star_single.hpp"
#include "../../splice_junction/star_junction.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <mutex>
#include <cstdlib>
using namespace krinon::star2711b;
using namespace krinon::star2711b::krinon_stitch;
namespace {
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
template<class T>T checked(Result<T> r){if(auto* e=std::get_if<Failure>(&r))throw std::runtime_error(e->message);return std::get<T>(std::move(r));}
struct Observations {std::mutex mutex;FlankTotals totals;std::uint64_t workers=0;};
class Worker final:public StageWorkspace {
 Observations& observations_;
public:std::unique_ptr<StageWorkspace> inner;FlankObserver observer;
 Worker(std::unique_ptr<StageWorkspace> w,Observations& o):observations_(o),inner(std::move(w)){std::lock_guard lock(o.mutex);if(++o.workers>32)throw std::runtime_error("flank worker bound");}
 const WorkspaceIdentity& identity()const noexcept override{return inner->identity();}void reset()noexcept override{inner->reset();}
 ~Worker(){std::lock_guard lock(observations_.mutex);observations_.totals.add(observer.totals);}
};
class Mapper final:public ISingleCandidateMapper {
 std::shared_ptr<const ISingleCandidateMapper> inner_;Observations& o_;
public:Mapper(std::shared_ptr<const ISingleCandidateMapper> m,Observations& o):inner_(std::move(m)),o_(o){}
 std::string_view backendId()const noexcept override{return "flank-observer-anchor-pair-normal";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override {auto r=inner_->createWorkspace(b);if(auto* e=std::get_if<Failure>(&r))return *e;return std::unique_ptr<StageWorkspace>(std::make_unique<Worker>(std::get<std::unique_ptr<StageWorkspace>>(std::move(r)),o_));}
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& base,CandidateSet& out)const override {
  auto& w=static_cast<Worker&>(base);FlankScope scope(w.observer);const auto t=Clock::now();
  const auto record=[&](bool failed){auto& totals=w.observer.totals;++totals.reads;totals.failed_reads+=failed;totals.mapping_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();};
  try{auto result=inner_->mapSingle(r,*w.inner,out);record(std::holds_alternative<Failure>(result));return result;}
  catch(...){record(true);throw;}
 }
};
static_assert(sizeof(Worker)+4096<65536);
static_assert((sizeof(Worker)+4096)*32+sizeof(Observations)+16384<2*1024*1024);
void requireEnv(const char* k,const char* expected){const auto* p=std::getenv(k);if(!p||std::string_view(p)!=expected)throw std::runtime_error(std::string("required explicit environment ")+k+"="+expected);}
}
int main(int argc,char** argv){try{
 if(argc!=6)throw std::runtime_error("usage: flank-profile-run GENOME FASTQ THREADS EXPECTED_READS NEW_OUTPUT_DIR");
 for(const auto& p:{std::pair{"KRINON_SEED_LOOKUP","legacy"},{"KRINON_SEED_GENOME","byte"},{"KRINON_WINDOW_IMPL","legacy"},{"KRINON_STITCH_IMPL","legacy"},{"KRINON_STITCH_GRAPH_STATS","0"},{"KRINON_CANDIDATE_REUSE","off"},{"KRINON_RESOLVED_REUSE","off"},{"KRINON_MATCH_RUN","scalar"},{"KRINON_SPLICE_SCAN","avx2"},{"KRINON_INDEX_ANON_HUGE","1"},{"KRINON_SE_CANDIDATE","anchor-pair"},{"KRINON_SE_INTERLEAVE","off"}})requireEnv(p.first,p.second);
 const auto started=Clock::now();const std::filesystem::path directory=argv[1],reads=argv[2],out=argv[5];const unsigned threads=std::stoul(argv[3]);const std::uint64_t expected=std::stoull(argv[4]);if(!expected||expected>1000000)throw std::runtime_error("fixed reads outside1..1M");if(threads<1||threads>32)throw std::runtime_error("threads outside fixed observation budget");
 if(!std::filesystem::create_directory(out))throw std::runtime_error("output must be new");
 auto reference=checked(loadGenomeReference(directory));const auto reference_seconds=elapsed(started);auto t=Clock::now();SuffixArrayIndexBackend backend({},false);auto index=checked(backend.load({"krinon-sa",directory/"index.sa",{}},reference));const auto index_seconds=elapsed(t);t=Clock::now();
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});auto finder=checked(bindSeedBackend("krinon",directory,index,reference,plan));const auto seed_seconds=elapsed(t);t=Clock::now();
 auto window=checked(bindWindowBackend("krinon",reference));auto stitch=checked(bindSingleStitchBackend("krinon",reference));if(stitch->backendId()!="krinon-single-stitch-v1")throw std::runtime_error("actual legacy stitch required");
 const auto bits=std::min<std::uint32_t>(16,reference->storage().chromosome_bin_bits);const WindowConfig wc{50,bits,reference->storage().chromosome_bin_bits-bits,(reference->storage().forward.size()+reference->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};const auto sc=defaultStarSingleStitchConfig();const CompatibilityLimits limits{650,1024,20,10000,255};const WorkspaceBudget budget{UINT64_MAX,128};
 auto actual=checked(makeAnchorPairMapper(reference,finder,window,stitch,{wc,sc,defaultStarScoreConfig(),limits},defaultStarSelectionConfig(),true));
 if(actual->backendId()!="anchor-pair-se-v1")throw std::runtime_error("actual21 anchor-pair/legacy_byte required");
 Observations observations;auto mapper=std::make_shared<Mapper>(actual,observations);auto projector=makeStarSingleSamProjector();const SinglePipelineConfig config{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),sc,limits};auto pipeline=checked(composeSinglePipeline(reference,{mapper,makeStarAlignmentSelector(),projector},config));
 auto source=checked(fastqSourceBackend().open({Layout::SE,{{{reads,{}}}},{},{}}));auto sink=checked(bufferedSamSinkBackend().open({out/"out.sam",{},{},{}}));auto header=checked(encodeSamHeader(*reference->view().metadata,config.sam,BaselineIdentity{"2.7.11b","flank-profile-validation",{},{},{},{}}));const auto setup_seconds=elapsed(t),load_seconds=elapsed(started);t=Clock::now();
 auto result=runParallelAlignment(*source,*sink,header,config.sj,*reference->view().metadata,threads,1ULL<<20,
 [&](){return pipeline->createWorkspace(budget);},
 [&](RawFragment&& raw,StageWorkspace& w,LegacyRandomState& rng)->Result<FragmentEffects>{if(raw.id.ordinal>=expected)return Failure{ErrorKind::Input,Stage::Input,raw.id,1,"fixed 1M limit exceeded"};auto& m=*raw.mates[0];auto read=prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),raw.id.ordinal);return pipeline->computeSingle(std::move(read),w,rng);});
 const auto mapping_seconds=elapsed(t);const auto aligned=checked(std::move(result));
 std::ofstream report(out/"profile.json");report<<std::setprecision(17)<<"{\"actual_mapper\":\"anchor-pair-se-v1\",\"actual_seed\":\"legacy_byte\",\"normal_profile_false\":true,\"worker_observation_bytes\":"<<sizeof(Worker)<<",\"fixed_stack_allowance_bytes\":4096,\"observation_bound_bytes\":"<<(sizeof(Worker)+4096)*32+sizeof(Observations)+16384<<",\"workers\":"<<observations.workers<<",\"reference_seconds\":"<<reference_seconds<<",\"index_seconds\":"<<index_seconds<<",\"seed_bind_seconds\":"<<seed_seconds<<",\"setup_seconds\":"<<setup_seconds<<",\"load_seconds\":"<<load_seconds<<",\"mapping_wall_seconds\":"<<mapping_seconds<<",\"whole_seconds\":"<<elapsed(started)<<",\"observations\":";observations.totals.write(report);report<<"}\n";report.close();
 if(!report||aligned.fragments!=expected||observations.totals.reads!=expected||observations.totals.invalid||observations.totals.failed_reads)throw std::runtime_error("fixed N/observation invariant");
 std::cout<<"fragments="<<aligned.fragments<<" records="<<aligned.sam_records<<" mapping_seconds="<<mapping_seconds<<'\n';
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
