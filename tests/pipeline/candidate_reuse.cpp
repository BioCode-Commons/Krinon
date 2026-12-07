#include "../../pipeline/single_end/candidate_reuse.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../selection/star_select.hpp"
#include "../../runtime/defaults.hpp"
#include "../../pipeline/single_end/pipeline.hpp"
#include "../../reference/genome.hpp"
#include "../../sam/star_single.hpp"
#include "../../splice_junction/star_junction.hpp"
#include "../../sam/encode.hpp"
#include <atomic>
#include <barrier>
#include <thread>
#include <functional>
#include <sstream>
#include <iostream>
#include <stdexcept>
using namespace krinon::star2711b;
using namespace reuse_detail;
void check(bool b,const char* m){if(!b)throw std::runtime_error(m);}
template<class T>T take(Result<T> r){if(auto* f=std::get_if<Failure>(&r))throw std::runtime_error(f->message);return std::get<T>(std::move(r));}
void good(Status r){if(auto* f=std::get_if<Failure>(&r))throw std::runtime_error(f->message);}
CandidateSet sample(){
 CandidateSet c{};c.generation={134};c.best=CandidateId{1};c.markers={999903,true,{}};
 for(unsigned i=0;i<2;++i){AlignmentCandidate a{};a.id={i};a.window={31+i};a.chromosome={i};a.orientation=Orientation::Reverse;a.original_read_orientation=Orientation::Forward;a.single_mate=i?std::optional<MateId>{}:MateId::Second;
 a.read_start={3};a.original_read_start={5};a.read_length=99;a.genome_start={1293};a.genome_length=800;a.chromosome_start=25;
 a.blocks={{{4},{112},17,MateId::First,JunctionId{15}},{{21},{912},27,MateId::Second,{}}};
 a.boundaries={{BoundaryKind::Intron,Motif::GT_AG,9,Strand::Minus,11,13},{BoundaryKind::MateGap,Motif::CT_GC,0,Strand::Unknown,0,0}};
 a.metrics={-12,1,2,3,4,5,6,7,8,9,10,11,12,{13,14,15},Strand::Plus,true};c.candidates.push_back(a);}
 c.windows={{{13},{{1},{0}}},{{7},{{0},{1},{0}}}};return c;
}
struct W:StageWorkspace{WorkspaceIdentity id{"fixture",1,""};WorkspaceBudget budget;unsigned stale=999;explicit W(WorkspaceBudget b):budget(b){}const WorkspaceIdentity& identity()const noexcept override{return id;}void reset()noexcept override{stale=0;}};
struct Mapper:ISingleCandidateMapper{
 mutable std::atomic<unsigned> calls{0};CandidateSet value=sample();bool failure=false;std::barrier<>* gate=nullptr;
 std::string_view backendId()const noexcept override{return "fixture";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override{return std::unique_ptr<StageWorkspace>(std::make_unique<W>(b));}
 Status mapSingle(const SingleMappingRead& r,StageWorkspace& base,CandidateSet& out)const override{
 ++calls;auto& w=static_cast<W&>(base);w.reset();check(!w.stale,"stale state");w.stale=1;if(gate)gate->arrive_and_wait();
 if(failure||!w.budget.scratch_bytes_max)return Failure{ErrorKind::Capacity,Stage::Stitch,r.view().fragment,1,"injected"};out=value;return std::monostate{};}
};
MappingRead input(){return prepareSingleFastq("@name","ACGTACGTACGT","IIIIIIIIIIII",0).mapping.view();}
SingleMappingRead typed(MappingRead r){return SingleMappingRead::fromPrepared(std::move(r));}
void codec(){auto base=sample();Bytes b;auto n=encodeCandidates(base,b);check(n>0,"encode fixture");CandidateSet out;check(decodeCandidates(std::span(b).first(n),out)&&equalCandidates(base,out),"roundtrip");
 std::vector<std::function<void(CandidateSet&)>> mutations;
 mutations.push_back([](auto& c){++c.generation.value;});
 mutations.push_back([](auto& c){++c.best->value;});
 mutations.push_back([](auto& c){++c.markers.legacy_map_marker;});
 mutations.push_back([](auto& c){++c.candidates[0].id.value;});
 mutations.push_back([](auto& c){++c.candidates[0].window.value;});
 mutations.push_back([](auto& c){++c.candidates[0].chromosome.value;});
 mutations.push_back([](auto& c){++c.candidates[0].read_start.value;});
 mutations.push_back([](auto& c){++c.candidates[0].original_read_start.value;});
 mutations.push_back([](auto& c){++c.candidates[0].read_length;});
 mutations.push_back([](auto& c){++c.candidates[0].genome_start.value;});
 mutations.push_back([](auto& c){++c.candidates[0].genome_length;});
 mutations.push_back([](auto& c){++c.candidates[0].chromosome_start;});
 mutations.push_back([](auto& c){++c.candidates[0].blocks[0].read_start.value;});
 mutations.push_back([](auto& c){++c.candidates[0].blocks[0].genome_start.value;});
 mutations.push_back([](auto& c){++c.candidates[0].blocks[0].length;});
 mutations.push_back([](auto& c){++c.candidates[0].blocks[0].sjdb->value;});
 mutations.push_back([](auto& c){++c.candidates[0].boundaries[0].annotation;});
 mutations.push_back([](auto& c){++c.candidates[0].boundaries[0].shift_left;});
 mutations.push_back([](auto& c){++c.candidates[0].boundaries[0].shift_right;});
 mutations.push_back([](auto& c){++c.windows[0].window.value;});
 mutations.push_back([](auto& c){++c.windows[0].ordered[0].value;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.score;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.matches;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.mismatches;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.mapped_length;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.extension_length;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.gap_count;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.gap_bases;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.deletion_count;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.deletion_bases;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.insertion_count;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.insertion_bases;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.unique_seeds;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.anchor_seeds;});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.intron_motif_counts[0];});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.intron_motif_counts[1];});
 mutations.push_back([](auto& c){++c.candidates[0].metrics.intron_motif_counts[2];});
 mutations.push_back([](auto& c){c.markers.normal_early_stop=false;});
 mutations.push_back([](auto& c){c.best={};});
 mutations.push_back([](auto& c){c.candidates[0].orientation=Orientation::Forward;});
 mutations.push_back([](auto& c){c.candidates[0].original_read_orientation=Orientation::Reverse;});
 mutations.push_back([](auto& c){c.candidates[0].single_mate=MateId::First;});
 mutations.push_back([](auto& c){c.candidates[0].blocks[0].mate=MateId::Second;});
 mutations.push_back([](auto& c){c.candidates[0].blocks[0].sjdb={};});
 mutations.push_back([](auto& c){c.candidates[0].boundaries[0].kind=BoundaryKind::Insertion;});
 mutations.push_back([](auto& c){c.candidates[0].boundaries[0].motif=Motif::CT_AC;});
 mutations.push_back([](auto& c){c.candidates[0].boundaries[0].strand=Strand::Plus;});
 mutations.push_back([](auto& c){c.candidates[0].metrics.motif_strand=Strand::Minus;});
 mutations.push_back([](auto& c){c.candidates[0].metrics.has_splice=false;});

 mutations.push_back([](auto& c){std::swap(c.candidates[0],c.candidates[1]);});mutations.push_back([](auto& c){std::swap(c.windows[0],c.windows[1]);});mutations.push_back([](auto& c){std::swap(c.candidates[0].blocks[0],c.candidates[0].blocks[1]);});mutations.push_back([](auto& c){std::swap(c.candidates[0].boundaries[0],c.candidates[0].boundaries[1]);});mutations.push_back([](auto& c){c.windows[0].ordered.pop_back();});
 for(auto mutate:mutations){auto changed=base;mutate(changed);check(!equalCandidates(changed,base),"independent comparator misses field");auto count=encodeCandidates(changed,b);check(count&&decodeCandidates(std::span(b).first(count),out)&&equalCandidates(changed,out),"mutated field roundtrip");}
 n=encodeCandidates(base,b);for(std::size_t end=0;end<n;++end){CandidateSet bad;check(!decodeCandidates(std::span(b).first(end),bad),"truncated serialization accepted");}
 for(auto value:{CandidateSet{},CandidateSet{{99},{},{},{},{789,true,{}}}}){n=encodeCandidates(value,b);check(n&&decodeCandidates(std::span(b).first(n),out)&&equalCandidates(value,out),"empty markers");}
 std::cout<<"candidate field mutations "<<mutations.size()<<'\n';
}
void keys(){auto r=input();Bytes original;const auto n=encodeKey(r,original);check(n>0,"key");auto changed=r;changed.fragment={19,999};Bytes b;check(encodeKey(changed,b)==n&&std::equal(b.begin(),b.begin()+n,original.begin()),"fragment in key");
 std::vector<std::function<void(MappingRead&)>> mutations;
 mutations.push_back([](auto& c){++c.mates[0].original_length;});
 mutations.push_back([](auto& c){++c.mates[0].clipped_length;});
 mutations.push_back([](auto& c){++c.mates[0].combined_forward_interval.begin.value;});
 mutations.push_back([](auto& c){++c.mates[0].combined_forward_interval.end.value;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.fixed_5p;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.fixed_3p;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.adapter_5p;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.adapter_3p;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.after_adapter_5p;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.after_adapter_3p;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.total_5p;});
 mutations.push_back([](auto& c){++c.mates[0].clipping.total_3p;});
 mutations.push_back([](auto& c){++c.budget.mismatch_limit;});
 mutations.push_back([](auto& c){++c.budget.legacy_Lread;});
 mutations.push_back([](auto& c){++c.budget.legacy_original_pair_length;});
 mutations.push_back([](auto& c){++c.budget.biological_bases;});

 mutations.push_back([](auto& c){c.mates[0].reverse_complemented_in_combined=!c.mates[0].reverse_complemented_in_combined;});mutations.push_back([](auto& c){c.revert_strand=!c.revert_strand;});mutations.push_back([](auto& c){c.mates.push_back(c.mates[0]);});
 for(unsigned k=0;k<3;++k){mutations.push_back([k](auto& c){c.encoded[k].push_back(BaseCode::N);});for(unsigned j=0;j<r.encoded[k].size();++j)mutations.push_back([k,j](auto& c){c.encoded[k][j]=BaseCode::GenomePadding;});}
 for(auto mutate:mutations){auto v=r;mutate(v);const auto m=encodeKey(v,b);check(m&&(m!=n||!std::equal(b.begin(),b.begin()+m,original.begin())),"missing key field");}
 std::cout<<"key field mutations "<<mutations.size()<<'\n';
}
void cached(){const WorkspaceBudget budget{UINT64_MAX,128};auto m=std::make_shared<Mapper>();auto cache=std::make_shared<CandidateReuseMapper>(m,CandidateReuseConfig{CandidateReuseMode::On,4,0,{}});auto w=take(cache->createWorkspace(budget));CandidateSet out;auto r=input();
 good(cache->mapSingle(typed(r),*w,out));check(m->calls==1&&equalCandidates(out,m->value),"first miss");out.candidates[0].blocks.clear();r.fragment.ordinal=35;good(cache->mapSingle(typed(r),*w,out));check(m->calls==1&&equalCandidates(out,m->value),"hit ownership");
 for(unsigned i=1;i<=4;++i){auto v=r;v.budget.mismatch_limit+=i;good(cache->mapSingle(typed(v),*w,out));}check(m->calls==5,"hash collision false hit");good(cache->mapSingle(typed(r),*w,out));check(m->calls==6,"FIFO full-set eviction");
 auto small=take(cache->createWorkspace({0,128}));check(std::holds_alternative<Failure>(cache->mapSingle(typed(r),*small,out)),"budget hit bypasses failure");
 auto other=std::make_shared<CandidateReuseMapper>(m,CandidateReuseConfig{CandidateReuseMode::On,4,0,{}});check(std::holds_alternative<Failure>(other->mapSingle(typed(r),*w,out)),"foreign workspace");
 w.reset();small.reset();std::ostringstream report;cache->writeReport(report);check(report.str().find("\"eviction\":2")!=std::string::npos,"eviction count");
 for(unsigned kind=0;kind<5;++kind){auto inner=std::make_shared<Mapper>();auto rr=input();if(kind==0)rr.encoded[0].resize(3000);if(kind==1)inner->value.candidates.resize(50,inner->value.candidates[0]);if(kind==2)inner->value.markers.diagnostics.push_back({Diagnostic::Level::Warning,Stage::Stitch,{}, {},"code","warning"});if(kind==3)inner->failure=true;if(kind==4)inner->value=CandidateSet{{42},{},{},{},{98,true,{}}};
 CandidateReuseMapper cc(inner,{CandidateReuseMode::On,4,0,{}});auto ww=take(cc.createWorkspace(budget));for(unsigned i=0;i<2;++i){auto result=cc.mapSingle(typed(rr),*ww,out);check(std::holds_alternative<Failure>(result)==(kind==3),"bypass status");}check(inner->calls==(kind==4?1:2),"uncacheable inserted");}
}
void parallel(){for(auto mode:{CandidateReuseMode::On,CandidateReuseMode::Shadow}){auto m=std::make_shared<Mapper>();std::barrier gate(32);m->gate=&gate;CandidateReuseMapper cache(m,{mode,4,UINT64_MAX,{}});std::vector<std::jthread> ts;std::atomic<unsigned> bad{0};
 for(unsigned i=0;i<32;++i)ts.emplace_back([&,i]{try{auto w=take(cache.createWorkspace({UINT64_MAX,128}));auto r=input();r.fragment.ordinal=i;CandidateSet out;good(cache.mapSingle(typed(r),*w,out));check(equalCandidates(out,m->value),"parallel result");}catch(...){++bad;}});for(auto& t:ts)t.join();check(!bad&&m->calls==32,"concurrent same-key miss");m->gate=nullptr;
 auto w=take(cache.createWorkspace({UINT64_MAX,128}));for(unsigned j=0;j<100;++j){auto r=input();r.fragment.ordinal=100+j;CandidateSet out;good(cache.mapSingle(typed(r),*w,out));check(equalCandidates(out,m->value),"shared immutable result");}check(m->calls==(mode==CandidateReuseMode::On?32:132),"shadow did not fresh map");}}

struct CountSelector:IAlignmentSelector{
 std::shared_ptr<const IAlignmentSelector> inner=makeStarAlignmentSelector();mutable unsigned calls=0;
 Status select(const MappingRead& r,const CandidateSet& c,const SelectionConfig& cfg,LegacyRandomState& rng,SelectionResult& out)const override{++calls;return inner->select(r,c,cfg,rng,out);}
};
void pipeline(){
 auto storage=std::make_shared<GenomeStorage>();auto bases=std::make_shared<std::vector<BaseCode>>(1000,BaseCode::A);storage->sequence_storage=bases;storage->forward=*bases;storage->metadata={{{{0},"chr1",{0},1000}},{1000},"test"};
 auto reference=std::make_shared<GenomeReferenceData>(storage,std::vector<SjdbEntry>{},std::vector<BaseCode>{},0);
 for(const auto order:{"Old_2.4","Random"}){
 auto direct=std::make_shared<Mapper>(),fresh=std::make_shared<Mapper>();CandidateSet c{};c.generation=reference->view().generation;c.best=CandidateId{0};
 for(unsigned i=0;i<2;++i){AlignmentCandidate a{};a.id={i};a.window={i};a.chromosome={0};a.single_mate=MateId::First;a.read_length=12;a.genome_start={20+20*i};a.genome_length=12;a.blocks={{{0},{20+20*i},12,MateId::First,{}}};a.metrics.score=12;a.metrics.matches=12;a.metrics.mapped_length=12;c.candidates.push_back(a);c.windows.push_back({{i},{{i}}});}
 direct->value=fresh->value=c;auto cache=std::make_shared<CandidateReuseMapper>(fresh,CandidateReuseConfig{CandidateReuseMode::On,4,0,{}});
 auto sel1=std::make_shared<CountSelector>(),sel2=std::make_shared<CountSelector>();
 SinglePipelineConfig cfg{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),defaultStarSingleStitchConfig(),{650,1024,20,10000,255}};cfg.select.outMultimapperOrder=order;
 auto a=take(composeSinglePipeline(reference,{direct,sel1,makeStarSingleSamProjector()},cfg));auto b=take(composeSinglePipeline(reference,{cache,sel2,makeStarSingleSamProjector()},cfg));auto wa=take(a->createWorkspace({UINT64_MAX,128})),wb=take(b->createWorkspace({UINT64_MAX,128}));LegacyRandomState ra{},rb{};ra.engine.seed(777);rb.engine.seed(777);
 for(unsigned i=0;i<100;++i){const std::string name="@read"+std::to_string(i),quality(12,char('A'+i%20));auto x=take(a->traceSingle(prepareSingleFastq(name,"AAAAAAAAAAAA",quality,i),*wa,ra));auto y=take(b->traceSingle(prepareSingleFastq(name,"AAAAAAAAAAAA",quality,i),*wb,rb));
 check(equalCandidates(x.candidates,y.candidates),"pipeline candidates");const auto ea=take(encodeSam(x.effects.fragment,x.effects.output)),eb=take(encodeSam(y.effects.fragment,y.effects.output));check(ea.sam==eb.sam,"SAM with name/quality/ordinal differs");
 check(y.effects.fragment.ordinal==i&&y.effects.output.records[0].qname==name.substr(1)&&y.effects.output.records[0].quality==quality,"cached perread output");check(ra.engine==rb.engine,"RNG consumption changed");}
 check(direct->calls==100&&fresh->calls==1&&sel1->calls==100&&sel2->calls==100,"pipeline skipped selector or cache miss");
 }
}

struct StubSeed:ISeedFinder{
 SeedDeliveryContract contract{};std::string_view backendId()const noexcept override{return "krinon-seed-v1";}
 const SeedDeliveryContract& outputContract()const noexcept override{return contract;}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const CompatibilityLimits&,const WorkspaceBudget& b)const override{return std::unique_ptr<StageWorkspace>(std::make_unique<W>(b));}
 Status find(const MappingRead&,StageWorkspace&,SeedBatch&)const override{return std::monostate{};}
};
void bindingAndMismatch(){
 auto inner=std::make_shared<Mapper>();StubSeed seed;
 check(take(bindCandidateReuse(inner,seed,"krinon","krinon",false,CandidateReuseMode::Off)).get()==inner.get(),"off changes mapper");
 for(auto [key,value]:std::initializer_list<std::pair<const char*,const char*>>{{"KRINON_INDEX_ANON_HUGE","1"},{"KRINON_SEED_LOOKUP","legacy"},{"KRINON_SEED_GENOME","packed3"},{"KRINON_PACKED_PACKER","bmi2"},{"KRINON_WINDOW_IMPL","legacy"},{"KRINON_MATCH_RUN","scalar"},{"KRINON_SPLICE_SCAN","avx2"}})setenv(key,value,1);
 check(std::holds_alternative<Failure>(bindCandidateReuse(inner,seed,"krinon","krinon",false,CandidateReuseMode::On)),"requested packed without actual allocated table");
 const auto mismatch=std::filesystem::temp_directory_path()/"reuse-injected-mismatch.txt";
 CandidateReuseMapper cache(inner,{CandidateReuseMode::Shadow,4,0,mismatch});auto w=take(cache.createWorkspace({UINT64_MAX,128}));CandidateSet out;good(cache.mapSingle(typed(input()),*w,out));++inner->value.candidates[0].metrics.matches;
 check(std::holds_alternative<Failure>(cache.mapSingle(typed(input()),*w,out)),"shadow mismatch did not fail");check(std::filesystem::file_size(mismatch)<20000,"mismatch material not bounded");
 auto different=std::make_shared<Mapper>();different->value.generation={999};CandidateReuseMapper isolated(different,{CandidateReuseMode::On,4,0,{}});auto other=take(isolated.createWorkspace({UINT64_MAX,128}));good(isolated.mapSingle(typed(input()),*other,out));check(out.generation.value==999&&different->calls==1,"cross binding reused reference/config");
}
int main(){try{codec();keys();cached();parallel();pipeline();bindingAndMismatch();std::cout<<"candidate reuse tests passed\n";}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
