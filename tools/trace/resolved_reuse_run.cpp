#include "../../runtime/mapping_backends.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/alignment_scheduler.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../pipeline/single_end/full_unique.hpp"
#include "../../pipeline/single_end/resolved_reuse.hpp"
#include "../../pipeline/single_end/candidate_reuse.hpp"
#include "../../selection/star_select.hpp"
#include "../../sam/star_single.hpp"
#include "../../splice_junction/star_junction.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <mutex>
using namespace krinon::star2711b;
namespace {
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
template<class T>T checked(Result<T> r){if(auto* e=std::get_if<Failure>(&r))throw std::runtime_error(e->message);return std::get<T>(std::move(r));}
struct Observations {std::mutex mutex;std::array<std::array<std::uint64_t,256>,2> quality{};};
class Worker final:public StageWorkspace {
 WorkspaceIdentity id_{"resolved-validation-observer",1,{}};Observations& observations_;
public:std::unique_ptr<StageWorkspace> inner;std::array<std::array<std::uint64_t,256>,2> quality{};
 Worker(std::unique_ptr<StageWorkspace> w,Observations& o):observations_(o),inner(std::move(w)){}
 const WorkspaceIdentity& identity()const noexcept override{return id_;}void reset()noexcept override{inner->reset();}
 ~Worker(){std::lock_guard lock(observations_.mutex);for(unsigned i=0;i<2;++i)for(unsigned j=0;j<256;++j)observations_.quality[i][j]+=quality[i][j];}
};
void statsJson(std::ostream& o,const StatsDelta& s){o<<'{';
#define FIELD(name) o<<"\"" #name "\":"<<s.name<<','
 FIELD(reads);FIELD(read_bases);FIELD(mapped_unique);FIELD(mapped_multiple);FIELD(mapped_bases);FIELD(mismatches);FIELD(insertion_count);FIELD(deletion_count);FIELD(insertion_bases);FIELD(deletion_bases);FIELD(mapped_portion);FIELD(annotated_splices);FIELD(unmapped_other);FIELD(unmapped_short);FIELD(unmapped_mismatch);FIELD(unmapped_multi);FIELD(unmapped_all);
#undef FIELD
 o<<"\"splices_by_motif\":[";for(unsigned i=0;i<7;++i){if(i)o<<',';o<<s.splices_by_motif[i];}o<<"]}";}
class Sink final:public IOutputSink {
 std::unique_ptr<IOutputSink> file_;std::filesystem::path path_;
public:StatsDelta stats{};Sink(std::unique_ptr<IOutputSink> f,std::filesystem::path p):file_(std::move(f)),path_(std::move(p)){}
 Status begin(std::span<const std::byte> h)override{return file_?file_->begin(h):Status{std::monostate{}};}
 Status submit(OutputBatch&& b)override{return file_?file_->submit(std::move(b)):Status{std::monostate{}};}
 bool concurrentWrites()const noexcept override{return true;}
 Status finish(std::span<const std::byte> sj,const WorkerStatistics& s)override{stats=s.totals;if(file_)return file_->finish(sj,s);std::ofstream out(path_/"out.SJ.out.tab",std::ios::binary);out.write(reinterpret_cast<const char*>(sj.data()),sj.size());if(!out)return Failure{ErrorKind::Io,Stage::Finish,{},1,"shadow SJ output failed"};return std::monostate{};}
 void cancel()noexcept override{if(file_)file_->cancel();}
};
}
int main(int argc,char** argv){try{
 if(argc!=6)throw std::runtime_error("usage: resolved-reuse-run GENOME FASTQ THREADS off|on|shadow NEW_OUTPUT_DIR");
 const auto started=Clock::now();const std::filesystem::path directory=argv[1],reads=argv[2],out=argv[5];const unsigned threads=std::stoul(argv[3]);const std::string mode=argv[4];
 if(threads<1||threads>32||(mode!="off"&&mode!="on"&&mode!="shadow"))throw std::runtime_error("invalid fixed mode/threads");const auto requested=mode=="off"?ResolvedReuseMode::Off:mode=="on"?ResolvedReuseMode::On:ResolvedReuseMode::Shadow;
 if(resolvedReuseModeFromEnvironment()!=requested||candidateReuseModeFromEnvironment()!=CandidateReuseMode::Off)throw std::runtime_error("explicit resolved mode/reuse-off environment required");
 if(!std::filesystem::create_directory(out))throw std::runtime_error("output must be new");
 const std::uint64_t expected=mode=="shadow"?535736296:1000000,expected_records=mode=="shadow"?580040573:1083805;
 auto reference=checked(loadGenomeReference(directory));const auto reference_seconds=elapsed(started);auto t=Clock::now();SuffixArrayIndexBackend backend({},false);auto index=checked(backend.load({"krinon-sa",directory/"index.sa",{}},reference));const auto index_seconds=elapsed(t);t=Clock::now();
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});auto finder=checked(bindSeedBackend("krinon",directory,index,reference,plan));const auto seed_seconds=elapsed(t);t=Clock::now();
 auto window=checked(bindWindowBackend("krinon",reference));auto stitch=checked(bindSingleStitchBackend("krinon",reference));const auto bits=std::min<std::uint32_t>(16,reference->storage().chromosome_bin_bits);const WindowConfig wc{50,bits,reference->storage().chromosome_bin_bits-bits,(reference->storage().forward.size()+reference->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};const auto sc=defaultStarSingleStitchConfig();const CompatibilityLimits limits{650,1024,20,10000,255};const WorkspaceBudget budget{UINT64_MAX,128};
 auto mapper=checked(makeFullUniqueMapper(reference,finder,window,stitch,{wc,sc,defaultStarScoreConfig(),limits},defaultStarSelectionConfig(),true,FullUniqueMode::Normal));if(mapper->backendId()!="full-unique-se-v1")throw std::runtime_error("actual 17 full-unique byte binding required");auto projector=makeStarSingleSamProjector();const SinglePipelineConfig config{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),sc,limits};auto pipeline=checked(composeSinglePipeline(reference,{mapper,makeStarAlignmentSelector(),projector},config));
 pipeline=checked(bindResolvedReuse(pipeline,reference,projector,config,{requested,{},out/"first-mismatch.txt"},true));const auto* cache=dynamic_cast<const ResolvedReusePipeline*>(pipeline.get());if(requested!=ResolvedReuseMode::Off&&!cache)throw std::runtime_error("actual resolved wrapper missing");
 auto source=checked(fastqSourceBackend().open({Layout::SE,{{{reads,{}}}},{},{}}));std::unique_ptr<IOutputSink> file;if(mode!="shadow")file=checked(bufferedSamSinkBackend().open({out/"out.Aligned.out.sam",{},{},(out/"out.").string()}));Sink sink(std::move(file),out);Observations observations;
 auto header=checked(encodeSamHeader(*reference->view().metadata,config.sam,BaselineIdentity{"2.7.11b","resolved-validation",{},{},{},{}}));const auto setup_seconds=elapsed(t),load_seconds=elapsed(started);t=Clock::now();
 auto result=runParallelAlignment(*source,sink,header,config.sj,*reference->view().metadata,threads,1ULL<<20,
 [&]()->Result<std::unique_ptr<StageWorkspace>>{auto w=pipeline->createWorkspace(budget);if(auto* e=std::get_if<Failure>(&w))return *e;return std::unique_ptr<StageWorkspace>(std::make_unique<Worker>(std::get<std::unique_ptr<StageWorkspace>>(std::move(w)),observations));},
 [&](RawFragment&& raw,StageWorkspace& base,LegacyRandomState& rng)->Result<FragmentEffects>{if(raw.id.ordinal>=expected)return Failure{ErrorKind::Input,Stage::Input,raw.id,1,"fixed validation read limit exceeded"};auto& w=static_cast<Worker&>(base);auto& m=*raw.mates[0];auto read=prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),raw.id.ordinal);auto effects=pipeline->computeSingle(std::move(read),*w.inner,rng);if(auto* value=std::get_if<FragmentEffects>(&effects))for(unsigned i=0;i<2;++i)for(const auto& q:value->quality.by_mate[i])w.quality[i][q.value]+=q.count;return effects;});
 const auto mapping_seconds=elapsed(t);std::ofstream report(out/"profile.json");report<<std::setprecision(17)<<"{\"mode\":\""<<mode<<"\",\"reference_seconds\":"<<reference_seconds<<",\"index_seconds\":"<<index_seconds<<",\"seed_bind_seconds\":"<<seed_seconds<<",\"setup_seconds\":"<<setup_seconds<<",\"load_seconds\":"<<load_seconds<<",\"mapping_wall_seconds\":"<<mapping_seconds<<",\"whole_seconds\":"<<elapsed(started)<<",\"cache\":";if(cache)cache->writeReport(report);else report<<"null";report<<",\"statistics\":";statsJson(report,sink.stats);report<<",\"quality_histogram\":[";for(unsigned i=0;i<2;++i){if(i)report<<',';report<<'[';for(unsigned j=0;j<256;++j){if(j)report<<',';report<<observations.quality[i][j];}report<<']';}report<<"]}\n";report.close();
 const auto aligned=checked(std::move(result));if(aligned.fragments!=expected||aligned.sam_records!=expected_records)throw std::runtime_error("fixed validation N/M differs from17");std::cout<<"fragments="<<aligned.fragments<<" records="<<aligned.sam_records<<" mapping_seconds="<<mapping_seconds<<'\n';
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
