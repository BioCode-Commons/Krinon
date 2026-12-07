#include "../../runtime/mapping_backends.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/alignment_scheduler.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../pipeline/single_end/anchor_pair.hpp"
#include "anchor_window_evidence.hpp"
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
template<class T>T checked(Result<T> r){if(auto* e=std::get_if<Failure>(&r)){std::ostringstream text;text<<"kind="<<int(e->kind)<<" stage="<<int(e->stage);if(e->fragment)text<<" file_group="<<e->fragment->file_group<<" ordinal="<<e->fragment->ordinal;text<<" "<<e->message;throw std::runtime_error(text.str());}return std::get<T>(std::move(r));}
void okay(Status r){checked(std::move(r));}
static_assert(sizeof(EncodedFragment)<=128);
struct Capture {CandidateSet alternate;AnchorUniqueAudit audit;StageWorkspace* mapper_workspace=nullptr;};
thread_local Capture* capture=nullptr;
class Adapter final:public ISingleCandidateMapper {
 std::shared_ptr<const AnchorUniqueMapper> mapper_;
public:explicit Adapter(std::shared_ptr<const AnchorUniqueMapper> m):mapper_(std::move(m)){}
 std::string_view backendId()const noexcept override{return "anchor-pair-shadow-adapter";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override{return mapper_->createWorkspace(b);}
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out)const override {
  if(!capture)return Failure{ErrorKind::Internal,Stage::Plan,r.view().fragment,1,"shadow capture not installed"};
  capture->mapper_workspace=nullptr;auto status=mapper_->mapShadow(r,w,out,capture->alternate,capture->audit);if(!std::holds_alternative<Failure>(status))capture->mapper_workspace=&w;return status;
 }
};
struct Counts {
 std::uint64_t reads=0,whole=0,attempted=0,accepted=0,forward=0,reverse=0,changed=0,seed=0,window=0,stitch=0,remaining=0,eligible_window=0,eligible_stitch=0,guard=0,dispatch=0,callback=0,management=0,single_window=0,single_stitch=0,postcondition=0,evidence=0,accepted_delivery=0,shadow_after_trace_ns=0,reverse_lookup=0,prefetched=0,reused=0,unused=0,prefix_reuse=0,direct_reuse=0;
 std::array<std::uint64_t,unsigned(AnchorUniqueReason::Count)> reasons{},reason_work{},reason_remaining{};
 std::array<std::uint64_t,3> mismatch_reads{},mismatch_work{};
 void add(const Capture& c,bool differs){const auto& a=c.audit;const auto& p=a.probe;++reads;whole+=bool(p.whole.hit);attempted+=p.attempted;accepted+=p.accepted;changed+=differs;seed+=a.seed_ns;window+=a.window_ns;stitch+=a.stitch_ns;guard+=p.guard_ns;dispatch+=p.dispatch_ns;callback+=p.callback_ns;management+=a.management_ns;reverse_lookup+=p.pair.reverse_lookup_ns;prefetched+=p.pair.prefetched;reused+=p.pair.reused;unused+=p.pair.unused;prefix_reuse+=p.pair.consumed_by==1;direct_reuse+=p.pair.consumed_by==2;single_window+=a.single_window_ns;single_stitch+=a.single_stitch_ns;postcondition+=a.postcondition_ns;const auto r=unsigned(p.reason);++reasons[r];reason_work[r]+=a.seed_ns+a.window_ns+a.stitch_ns;reason_remaining[r]+=p.remaining_seed_ns+a.window_ns+a.stitch_ns;
 if(p.accepted){forward+=p.hit->full.orientation==Orientation::Forward;reverse+=p.hit->full.orientation==Orientation::Reverse;remaining+=p.remaining_seed_ns;accepted_delivery+=p.delivery_ns;eligible_window+=a.window_ns;eligible_stitch+=a.stitch_ns;++mismatch_reads.at(p.hit->mismatches);mismatch_work.at(p.hit->mismatches)+=p.remaining_seed_ns+a.window_ns+a.stitch_ns;}}
 void merge(const Counts& a){
#define ADD(x) x+=a.x
 ADD(reads);ADD(whole);ADD(attempted);ADD(accepted);ADD(forward);ADD(reverse);ADD(changed);ADD(seed);ADD(window);ADD(stitch);ADD(remaining);ADD(eligible_window);ADD(eligible_stitch);ADD(guard);ADD(dispatch);ADD(callback);ADD(management);ADD(single_window);ADD(single_stitch);ADD(postcondition);ADD(evidence);ADD(accepted_delivery);ADD(shadow_after_trace_ns);ADD(reverse_lookup);ADD(prefetched);ADD(reused);ADD(unused);ADD(prefix_reuse);ADD(direct_reuse);
#undef ADD
 for(unsigned i=0;i<reasons.size();++i){reasons[i]+=a.reasons[i];reason_work[i]+=a.reason_work[i];reason_remaining[i]+=a.reason_remaining[i];}for(unsigned i=0;i<3;++i){mismatch_reads[i]+=a.mismatch_reads[i];mismatch_work[i]+=a.mismatch_work[i];}}
};
void writeCounts(std::ostream& o,const Counts& c){o<<'{';
#define F(x) o<<"\"" #x "\":"<<c.x<<','
 F(reads);F(whole);F(attempted);F(accepted);F(forward);F(reverse);F(changed);F(seed);F(window);F(stitch);F(remaining);F(eligible_window);F(eligible_stitch);F(guard);F(dispatch);F(callback);F(management);F(single_window);F(single_stitch);F(postcondition);F(evidence);F(accepted_delivery);F(shadow_after_trace_ns);F(reverse_lookup);F(prefetched);F(reused);F(unused);F(prefix_reuse);F(direct_reuse);
#undef F
 o<<"\"reasons\":{";for(unsigned i=0;i<c.reasons.size();++i){if(i)o<<',';o<<'"'<<anchorUniqueReasonName(AnchorUniqueReason(i))<<"\":{\"reads\":"<<c.reasons[i]<<",\"raw_three_stage_ns\":"<<c.reason_work[i]<<",\"remaining_three_stage_ns\":"<<c.reason_remaining[i]<<'}';}o<<"},\"mismatch\":[";for(unsigned i=0;i<3;++i){if(i)o<<',';o<<"{\"reads\":"<<c.mismatch_reads[i]<<",\"fresh_remaining_ns\":"<<c.mismatch_work[i]<<'}';}o<<"]}";
}
std::string jsonQuoted(std::string_view s){std::ostringstream o;o<<'"';for(unsigned char c:s){if(c=='"'||c=='\\')o<<'\\'<<c;else if(c<32)o<<"\\u00"<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(c)<<std::dec;else o<<c;}o<<'"';return o.str();}
std::string jsonBytes(const std::vector<std::byte>& s){return jsonQuoted(std::string_view(reinterpret_cast<const char*>(s.data()),s.size()));}
void candidates(std::ostream& o,const CandidateSet& set){o<<"{\"best\":"<<(set.best?std::to_string(set.best->value):"null")<<",\"marker\":"<<set.markers.legacy_map_marker<<",\"early_stop\":"<<set.markers.normal_early_stop<<",\"diagnostics\":[";bool df=true;for(const auto& d:set.markers.diagnostics){if(!df)o<<',';df=false;o<<"{\"level\":"<<int(d.level)<<",\"stage\":"<<int(d.stage)<<",\"source\":"<<jsonQuoted(d.source.string())<<",\"code\":"<<jsonQuoted(d.code)<<",\"message\":"<<jsonQuoted(d.message)<<'}';}o<<"],\"candidates\":[";bool first=true;for(const auto& c:set.candidates){if(!first)o<<',';first=false;o<<"{\"id\":"<<c.id.value<<",\"window\":"<<c.window.value<<",\"chr\":"<<c.chromosome.value<<",\"orientation\":"<<unsigned(c.orientation)<<",\"score\":"<<c.metrics.score<<",\"matches\":"<<c.metrics.matches<<",\"mismatches\":"<<c.metrics.mismatches<<",\"unique_seeds\":"<<c.metrics.unique_seeds<<",\"anchor_seeds\":"<<c.metrics.anchor_seeds<<",\"read_start\":"<<c.read_start.value<<",\"original_read_start\":"<<c.original_read_start.value<<",\"read_length\":"<<c.read_length<<",\"genome_start\":"<<c.genome_start.value<<",\"genome_length\":"<<c.genome_length<<",\"mapped_length\":"<<c.metrics.mapped_length<<",\"extension_length\":"<<c.metrics.extension_length<<",\"gap_count\":"<<c.metrics.gap_count<<",\"gap_bases\":"<<c.metrics.gap_bases<<",\"insertion_count\":"<<c.metrics.insertion_count<<",\"insertion_bases\":"<<c.metrics.insertion_bases<<",\"deletion_count\":"<<c.metrics.deletion_count<<",\"deletion_bases\":"<<c.metrics.deletion_bases<<",\"blocks\":[";bool f=true;for(const auto& b:c.blocks){if(!f)o<<',';f=false;o<<'['<<b.read_start.value<<','<<b.genome_start.value<<','<<b.length<<','<<(b.sjdb?std::to_string(b.sjdb->value):"null")<<']';}o<<"],\"boundaries\":[";f=true;for(const auto& b:c.boundaries){if(!f)o<<',';f=false;o<<'['<<unsigned(b.kind)<<','<<unsigned(b.motif)<<','<<unsigned(b.annotation)<<','<<unsigned(b.strand)<<','<<b.shift_left<<','<<b.shift_right<<']';}o<<"]}";}o<<"]}";}
void selection(std::ostream& o,const SelectionResult& s,const FilterDecision& f){o<<"{\"best\":"<<(s.best?std::to_string(s.best->value):"null")<<",\"best_score\":"<<s.best_score<<",\"candidate_count\":"<<s.candidate_count<<",\"normalized\":"<<s.normalized_coordinates_valid<<",\"filter\":["<<unsigned(f.mapping)<<','<<unsigned(f.reason)<<','<<f.legacy_unmap_type<<"],\"ordered\":[";bool first=true;for(const auto& v:s.ordered){if(!first)o<<',';first=false;o<<'['<<v.candidate.value<<','<<v.primary<<','<<v.original_read_start.value<<','<<v.chromosome_relative_start<<']';}o<<"]}";}
struct Shared {std::mutex mutex;Counts total;std::array<Counts,10> segments{};std::ofstream evidence,facts,accepted;std::uint64_t evidence_records=0;std::atomic<bool> io_failed=false;
 explicit Shared(const std::filesystem::path& p):evidence(p/"candidate-evidence.jsonl"),facts(p/"read-facts.tsv"),accepted(p/"accepted.tsv"){if(!evidence||!facts||!accepted)throw std::runtime_error("cannot open bounded evidence");facts<<"ordinal\treason\tL\tP\traw_begin\traw_end\twhole\tattempted\taccepted\tm\tremaining_seed_ns\twindow_ns\tstitch_ns\tguard_ns\tdispatch_ns\tcallback_ns\tmanagement_ns\tdelivery_ns\treverse_lookup_ns\tprefetched\treused\tunused\tconsumed_by\tQ\treverse_length\treverse_begin\treverse_end\n";accepted<<"ordinal\tsequence\tP\traw_begin\traw_end\tphysical\tchr\torientation\tseed_genome\tfull_genome\tm\tscore\tj\tQ\treverse_length\treverse_begin\treverse_end\treverse_physical\n";}
 void check(std::optional<FragmentId> fragment={}){if(!evidence||!facts||!accepted)okay(Failure{ErrorKind::Io,Stage::Commit,fragment,1,"evidence stream write failed"});if(evidence.tellp()>std::streamoff(1ULL<<30)||facts.tellp()>std::streamoff(512ULL<<20)||accepted.tellp()>std::streamoff(512ULL<<20))okay(Failure{ErrorKind::Capacity,Stage::Commit,fragment,1,"explicit evidence disk bound exceeded; no evidence dropped"});}
 void finish(){check();okay(closeAnchorEvidenceStream(evidence,"candidate-evidence"));okay(closeAnchorEvidenceStream(facts,"read-facts"));okay(closeAnchorEvidenceStream(accepted,"accepted"));}

};
class Workspace final:public StageWorkspace {
 WorkspaceIdentity id_{"anchor-pair-shadow-worker",1,{}};IOutputSink& sink_;Shared& shared_;
public:
 std::unique_ptr<StageWorkspace> pipeline,sam;OutputBatch output;std::size_t bytes=0;Counts counts;std::array<Counts,10> segments{};
 Workspace(std::unique_ptr<StageWorkspace> p,std::unique_ptr<StageWorkspace> s,IOutputSink& sink,Shared& shared):sink_(sink),shared_(shared),pipeline(std::move(p)),sam(std::move(s)){output.fragments.reserve(256);}
 const WorkspaceIdentity& identity()const noexcept override{return id_;}void reset()noexcept override{}
 void flush(){if(output.fragments.empty())return;okay(sink_.submit(std::move(output)));output={};output.fragments.reserve(256);bytes=0;}
 ~Workspace(){try{flush();}catch(...){shared_.io_failed=true;}std::lock_guard lock(shared_.mutex);shared_.total.merge(counts);for(unsigned i=0;i<segments.size();++i)shared_.segments[i].merge(segments[i]);}
};
}
int main(int argc,char** argv){try{
 if(argc!=6)throw std::runtime_error("usage: anchor-pair-shadow GENOME FIXED_1M_FASTQ THREADS EXPECTED_READS OUTPUT_DIRECTORY");
 const auto started=Clock::now();const std::filesystem::path directory=argv[1],reads=argv[2],out=argv[5];const unsigned threads=std::stoul(argv[3]);const std::uint64_t expected=std::stoull(argv[4]);if(!expected||expected>1000000)throw std::runtime_error("expected reads must be 1..1000000");if(threads<1||threads>32)throw std::runtime_error("threads must be 1..32");if(!std::filesystem::create_directory(out))throw std::runtime_error("output directory must be new");
 auto reference=checked(loadGenomeReference(directory));const auto reference_seconds=elapsed(started);auto t=Clock::now();SuffixArrayIndexBackend backend({},false);auto index=checked(backend.load({"krinon-sa",directory/"index.sa",{}},reference));const auto index_seconds=elapsed(t);t=Clock::now();
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=checked(bindSeedBackend("krinon",directory,index,reference,plan));const auto seed_seconds=elapsed(t);t=Clock::now();auto window=checked(bindWindowBackend("krinon",reference));auto stitch=checked(bindSingleStitchBackend("krinon",reference));const auto bits=std::min<std::uint32_t>(16,reference->storage().chromosome_bin_bits);
 const WindowConfig wc{50,bits,reference->storage().chromosome_bin_bits-bits,(reference->storage().forward.size()+reference->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};const auto sc=defaultStarSingleStitchConfig();const CompatibilityLimits limits{650,1024,20,10000,255};const WorkspaceBudget budget{UINT64_MAX,128};
 auto mapper=std::dynamic_pointer_cast<const AnchorUniqueMapper>(checked(makeAnchorPairMapper(reference,finder,window,stitch,{wc,sc,defaultStarScoreConfig(),limits},defaultStarSelectionConfig(),true)));if(!mapper||mapper->backendId()!="anchor-pair-se-v1")throw std::runtime_error("fixed shadow requires supported actual binding");auto selector=makeStarAlignmentSelector();auto projector=makeStarSingleSamProjector();
 const SinglePipelineConfig config{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),sc,limits};auto pipeline=checked(composeSinglePipeline(reference,{std::make_shared<Adapter>(mapper),selector,projector},config));
 auto source=checked(fastqSourceBackend().open({Layout::SE,{{{reads,{}}}},{},{}}));auto baseline=checked(bufferedSamSinkBackend().open({out/"baseline.sam",{},{},{}}));auto strategy=checked(bufferedSamSinkBackend().open({out/"strategy.sam",{},{},{}}));auto header=checked(encodeSamHeader(*reference->view().metadata,config.sam,BaselineIdentity{"2.7.11b","anchor-pair-shadow",{},{},{},{}}));okay(strategy->begin(header));Shared shared(out);
 const auto setup_seconds=elapsed(t),load_seconds=elapsed(started);t=Clock::now();
 auto result=runParallelAlignment(*source,*baseline,header,config.sj,*reference->view().metadata,threads,1ULL<<20,
 [&]()->Result<std::unique_ptr<StageWorkspace>>{return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>(checked(pipeline->createWorkspace(budget)),checked(projector->createWorkspace(config.sam,limits,budget)),*strategy,shared));},
 [&](RawFragment&& raw,StageWorkspace& base,LegacyRandomState& rng)->Result<FragmentEffects>{
  if(raw.id.ordinal>=expected)return Failure{ErrorKind::Input,Stage::Input,raw.id,1,"shadow limited to fixed 1M"};
  auto& w=static_cast<Workspace&>(base);auto& m=*raw.mates[0];auto read=prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),raw.id.ordinal);Capture local;capture=&local;const auto before=rng;auto completed=pipeline->traceSingle(std::move(read),*w.pipeline,rng);capture=nullptr;auto done=checked(std::move(completed));const auto after_trace=Clock::now();
  if(!(rng.engine==before.engine)||rng.uniform_0_1.param()!=before.uniform_0_1.param())throw std::runtime_error("Old_2.4 unexpectedly consumed production RNG");
  EncodedFragment hypothetical;bool changed=false;
  if(local.audit.probe.accepted){auto independent=before;SelectionResult selected;okay(selector->select(done.read.mapping.view(),local.alternate,config.select,independent,selected));if(!(independent.engine==before.engine))throw std::runtime_error("hypothetical consumed RNG");auto filter=checked(filterRead(done.read.mapping.view(),local.alternate,selected,config.filter));auto output=checked(projector->projectSingle(done.read,local.alternate,selected,filter,reference->view(),config.sam,config.select,config.stitch,*w.sam));hypothetical=checked(encodeSam(done.effects.fragment,output));const auto original=checked(encodeSam(done.effects.fragment,done.effects.output));changed=hypothetical.sam!=original.sam;
   if(changed){std::lock_guard lock(shared.mutex);auto& evidence=shared.evidence;evidence<<"{\"ordinal\":"<<raw.id.ordinal<<",\"name\":"<<jsonQuoted(done.read.output_name)<<",\"sequence\":"<<jsonQuoted(done.read.original.mate.sequence)<<",\"quality\":"<<jsonQuoted(done.read.quality_for_output)<<",\"baseline_sam\":"<<jsonBytes(original.sam)<<",\"strategy_sam\":"<<jsonBytes(hypothetical.sam)<<",\"baseline\":";candidates(evidence,done.candidates);evidence<<",\"strategy\":";candidates(evidence,local.alternate);evidence<<",\"baseline_selection\":";selection(evidence,done.selection,done.filter);evidence<<",\"strategy_selection\":";selection(evidence,selected,filter);evidence<<",\"baseline_windows\":";if(!local.mapper_workspace)okay(Failure{ErrorKind::Internal,Stage::Window,done.effects.fragment,1,"successful shadow mapper workspace missing"});const auto visit_start=Clock::now();AnchorWindowEvidence windows{evidence,*local.audit.probe.hit,done.effects.fragment};okay(mapper->visitShadowWindows(*local.mapper_workspace,done.effects.fragment,&windows,writeAnchorWindowEvidence));w.counts.evidence+=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-visit_start).count();evidence<<"}\n";++shared.evidence_records;shared.check(done.effects.fragment);}

  }else hypothetical=checked(encodeSam(done.effects.fragment,done.effects.output));
  {const auto& a=local.audit;const auto& p=a.probe;std::lock_guard lock(shared.mutex);shared.facts<<raw.id.ordinal<<'\t'<<anchorUniqueReasonName(p.reason)<<'\t'<<p.length<<'\t'<<p.prefix<<'\t'<<p.raw_begin<<'\t'<<p.raw_end<<'\t'<<bool(p.whole.hit)<<'\t'<<p.attempted<<'\t'<<p.accepted<<'\t'<<(p.hit?p.hit->mismatches:0)<<'\t'<<p.remaining_seed_ns<<'\t'<<a.window_ns<<'\t'<<a.stitch_ns<<'\t'<<p.guard_ns<<'\t'<<p.dispatch_ns<<'\t'<<p.callback_ns<<'\t'<<a.management_ns<<'\t'<<p.delivery_ns<<'\t'<<p.pair.reverse_lookup_ns<<'\t'<<p.pair.prefetched<<'\t'<<p.pair.reused<<'\t'<<p.pair.unused<<'\t'<<p.pair.consumed_by<<'\t'<<p.pair.suffix<<'\t'<<p.pair.reverse_length<<'\t'<<p.pair.reverse_begin<<'\t'<<p.pair.reverse_end<<'\n';
   if(p.accepted){const auto& h=*p.hit;shared.accepted<<raw.id.ordinal<<'\t'<<done.read.original.mate.sequence<<'\t'<<p.prefix<<'\t'<<p.raw_begin<<'\t'<<p.raw_end<<'\t'<<h.full.physical<<'\t'<<h.full.chromosome.value<<'\t'<<unsigned(h.full.orientation)<<'\t'<<h.prefix.genome_start.value<<'\t'<<h.full.genome_start.value<<'\t'<<h.mismatches<<'\t'<<local.alternate.candidates[0].metrics.score<<'\t'<<p.pair.last_mismatch<<'\t'<<p.pair.suffix<<'\t'<<p.pair.reverse_length<<'\t'<<p.pair.reverse_begin<<'\t'<<p.pair.reverse_end<<'\t'<<p.pair.reverse_physical<<'\n';}shared.check(done.effects.fragment);}
  w.counts.add(local,changed);w.segments[raw.id.ordinal/100000].add(local,changed);w.bytes+=hypothetical.sam.size();w.output.fragments.push_back(std::move(hypothetical));if(w.bytes>=65536)w.flush();w.counts.shadow_after_trace_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-after_trace).count();return std::move(done.effects);
 });
 const auto mapping_seconds=elapsed(t);auto aligned=checked(std::move(result));if(shared.io_failed)throw std::runtime_error("shadow output flush failed");okay(strategy->finish({},WorkerStatistics{}));shared.finish();if(aligned.fragments!=expected)throw std::runtime_error("fixed shadow must contain exactly 1M reads");
 std::ofstream report(out/"profile.json");report<<std::setprecision(17)<<"{\"reference_seconds\":"<<reference_seconds<<",\"index_seconds\":"<<index_seconds<<",\"seed_bind_seconds\":"<<seed_seconds<<",\"setup_seconds\":"<<setup_seconds<<",\"load_seconds\":"<<load_seconds<<",\"mapping_wall_seconds\":"<<mapping_seconds<<",\"whole_seconds\":"<<elapsed(started)<<",\"baseline_records\":"<<aligned.sam_records<<",\"evidence_records\":"<<shared.evidence_records<<",\"evidence_dropped\":0"<<",\"total\":";writeCounts(report,shared.total);report<<",\"segments\":[";for(unsigned i=0;i<10;++i){if(i)report<<',';writeCounts(report,shared.segments[i]);}report<<"]}\n";okay(closeAnchorEvidenceStream(report,"profile"));std::cout<<"fragments="<<aligned.fragments<<" records="<<aligned.sam_records<<" eligible="<<shared.total.accepted<<" SAM_changed="<<shared.total.changed<<'\n';
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
