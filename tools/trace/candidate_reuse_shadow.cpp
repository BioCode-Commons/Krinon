#include "../../runtime/mapping_backends.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/alignment_scheduler.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../pipeline/single_end/candidate_reuse.hpp"
#include "../../pipeline/single_end/pipeline.hpp"
#include "../../selection/star_select.hpp"
#include "../../sam/star_single.hpp"
#include "../../splice_junction/star_junction.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <algorithm>
using namespace krinon::star2711b;
namespace {
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
template<class T>T checked(Result<T> r){if(auto* e=std::get_if<Failure>(&r))throw std::runtime_error(e->message);return std::get<T>(std::move(r));}
class Discard final:public IOutputSink{
public:Status begin(std::span<const std::byte>)override{return std::monostate{};}
Status submit(OutputBatch&&)override{return std::monostate{};}
bool concurrentWrites()const noexcept override{return true;}
Status finish(std::span<const std::byte>,const WorkerStatistics&)override{return std::monostate{};}
void cancel()noexcept override{}
};
}
int main(int argc,char** argv){
 try{
 if(argc!=5)throw std::runtime_error("usage: candidate-reuse-shadow GENOME FASTQ THREADS OUTPUT_JSON");
 const auto started=Clock::now();const std::filesystem::path directory=argv[1],reads=argv[2],output=argv[4];const unsigned threads=std::stoul(argv[3]);
 if(threads<1||threads>256)throw std::runtime_error("unsupported threads");
 if(candidateReuseModeFromEnvironment()!=CandidateReuseMode::Shadow)throw std::runtime_error("probe requires explicit shadow mode");
 auto reference=checked(loadGenomeReference(directory));const auto reference_seconds=elapsed(started);auto t=Clock::now();
 SuffixArrayIndexBackend backend({},false);auto index=checked(backend.load({"krinon-sa",directory/"index.sa",{}},reference));const auto index_seconds=elapsed(t);t=Clock::now();
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=checked(bindSeedBackend("krinon",directory,index,reference,plan));const auto seed_seconds=elapsed(t);t=Clock::now();
 auto window=checked(bindWindowBackend("krinon",reference));auto stitch=checked(bindSingleStitchBackend("krinon",reference));
 const auto bits=std::min<std::uint32_t>(16,reference->storage().chromosome_bin_bits);
 const WindowConfig window_config{50,bits,reference->storage().chromosome_bin_bits-bits,(reference->storage().forward.size()+reference->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};
 const auto stitch_config=defaultStarSingleStitchConfig();const CompatibilityLimits limits{650,1024,20,10000,255};const WorkspaceBudget budget{UINT64_MAX,128};
 auto mapper=checked(composeSingleCandidateMapper(reference,finder,window,stitch,{window_config,stitch_config,defaultStarScoreConfig(),limits}));
 mapper=checked(bindCandidateReuse(mapper,*finder,"krinon","krinon",false,CandidateReuseMode::Shadow,output.string()+".mismatch.txt"));
 auto cache=std::dynamic_pointer_cast<const CandidateReuseMapper>(mapper);if(!cache)throw std::runtime_error("shadow wrapper not bound");
 const SinglePipelineConfig config{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),stitch_config,limits};
 auto pipeline=checked(composeSinglePipeline(reference,{mapper,makeStarAlignmentSelector(),makeStarSingleSamProjector()},config));
 auto source=checked(fastqSourceBackend().open({Layout::SE,{{{reads,{}}}},{},{}}));
 const auto setup_seconds=elapsed(t),load_seconds=elapsed(started);Discard sink;t=Clock::now();
 auto result=runParallelAlignment(*source,sink,{},config.sj,*reference->view().metadata,threads,1ULL<<20,
 [pipeline,budget]{return pipeline->createWorkspace(budget);},
 [pipeline](RawFragment&& raw,StageWorkspace& w,LegacyRandomState& rng)->Result<FragmentEffects>{auto& m=*raw.mates[0];auto read=prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),raw.id.ordinal);return pipeline->computeSingle(std::move(read),w,rng);});
 const auto mapping_seconds=elapsed(t);std::ofstream report(output);report<<std::setprecision(17)<<"{\"reference_seconds\":"<<reference_seconds<<",\"index_seconds\":"<<index_seconds<<",\"seed_bind_seconds\":"<<seed_seconds<<",\"setup_seconds\":"<<setup_seconds<<",\"load_seconds\":"<<load_seconds<<",\"mapping_wall_seconds\":"<<mapping_seconds<<",\"whole_seconds\":"<<elapsed(started)<<",\"cache\":";cache->writeReport(report);report<<"}\n";report.close();
 const auto aligned=checked(std::move(result));std::cout<<"fragments="<<aligned.fragments<<" records="<<aligned.sam_records<<" mapping_seconds="<<mapping_seconds<<'\n';
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
