#include "../../stitching/krinon_compact_direct.hpp"
#include "../../stitching/krinon_compact.hpp"
#include "../../pipeline/single_end/full_unique.hpp"
#include "../../pipeline/single_end/resolved_reuse.hpp"
#include "../../pipeline/single_end/resolved_codec.hpp"
#include "../../splice_junction/star_junction.hpp"
#include <chrono>
#include "../../seed_search/krinon_search.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../runtime/reference_service.hpp"
#include "../../runtime/defaults.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../index/physical_sequence.hpp"
#include <algorithm>
#include "../../reference/synthetic_junction.hpp"
#include "../../window/krinon_window.hpp"
#include "../../stitching/krinon_stitch.hpp"
#include "../../selection/star_select.hpp"
#include "../../sam/star_single.hpp"
#include "../../sam/encode.hpp"
#include <atomic>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <thread>
using namespace krinon::star2711b;
namespace {
auto testedKrinonStitcher(ReferenceLease reference){
#ifdef KRINON_TEST_DIRECT
 return makeKrinonCompactDirectSingleStitcher(reference);
#elif defined(KRINON_TEST_COMPACT)
 return makeKrinonCompactSingleStitcher(std::move(reference));
#else
 return makeKrinonSingleStitcher(std::move(reference));
#endif
}

void require(bool value,const char* msg){if(!value)throw std::runtime_error(msg);}
template<class T>T checked(Result<T> r){if(auto* e=std::get_if<Failure>(&r))throw std::runtime_error(e->message);return std::get<T>(std::move(r));}
void okay(Status r){checked(std::move(r));}
std::string seedSnapshot(const SuffixSeedSearchResult& result) {
    std::ostringstream out;
    const auto& c=result.counters;
    out<<result.map_marker<<':'<<c.all_alignments<<':'<<c.unique_alignments<<':'<<c.multiple_alignments
       <<':'<<c.min_multimaps<<':'<<c.min_multimap_length<<':'<<c.max_unique_length<<':'<<c.no_good_piece_length;
    for (const auto& split:result.splits)
        out<<'|'<<split.read.begin.value<<','<<split.read.end.value<<','<<unsigned(split.mate);
    for (const auto& p:result.pieces)
        out<<';'<<p.read_start<<','<<p.length<<','<<p.direction<<','<<p.multiplicity
           <<','<<p.sa_begin<<','<<p.sa_end<<','<<p.fragment;
    for (const auto& direction:result.prefixes) {
        out<<'/';
        for (const auto& p:direction) out<<p.length<<','<<p.begin<<','<<p.end<<';';
    }
    return out.str();
}
std::string statusText(const Status& status) {
    if (const auto* f=std::get_if<Failure>(&status)) {
        std::ostringstream out;
        out<<unsigned(f->kind)<<':'<<unsigned(f->stage)<<':'<<f->legacy_exit_code<<':'<<f->message;
        if (f->fragment) out<<':'<<f->fragment->file_group<<':'<<f->fragment->ordinal;
        return out.str();
    }
    return "success";
}
std::string candidateSnapshot(const CandidateSet& set) {
    std::ostringstream s;
    s << set.generation.value << ':' << set.markers.normal_early_stop << ':' << set.markers.legacy_map_marker << ':' << (set.best ? set.best->value : UINT64_MAX);
    for(const auto& d:set.markers.diagnostics)s << 'D' << int(d.level) << ':' << int(d.stage) << ':' << d.source << ':' << d.line.value_or(UINT64_MAX) << ':' << d.code << ':' << d.message;
    for (const auto& window : set.windows) {
        s << 'W' << window.window.value;
        for (const auto id : window.ordered) s << ',' << id.value;
    }
    for (const auto& c : set.candidates) {
        s << 'C' << c.id.value << ',' << c.window.value << ',' << c.chromosome.value << ',' << int(c.orientation)
          << ',' << int(c.original_read_orientation) << ',' << (c.single_mate ? int(*c.single_mate) : -1)
          << ',' << c.read_start.value << ',' << c.original_read_start.value << ',' << c.read_length
          << ',' << c.genome_start.value << ',' << c.genome_length << ',' << c.chromosome_start;
        const auto& m = c.metrics;
        s << 'M' << m.score << ',' << m.matches << ',' << m.mismatches << ',' << m.mapped_length
          << ',' << m.extension_length << ',' << m.gap_count << ',' << m.gap_bases << ',' << m.deletion_count
          << ',' << m.deletion_bases << ',' << m.insertion_count << ',' << m.insertion_bases << ',' << m.unique_seeds
          << ',' << m.anchor_seeds << ',' << m.intron_motif_counts[0] << ',' << m.intron_motif_counts[1]
          << ',' << m.intron_motif_counts[2] << ',' << int(m.motif_strand) << ',' << m.has_splice;
        for (const auto& b : c.blocks) s << 'B' << b.read_start.value << ',' << b.genome_start.value << ',' << b.length
            << ',' << int(b.mate) << ',' << (b.sjdb ? b.sjdb->value : UINT64_MAX);
        for (const auto& b : c.boundaries) s << 'J' << int(b.kind) << ',' << int(b.motif) << ',' << int(b.annotation)
            << ',' << int(b.strand) << ',' << b.shift_left << ',' << b.shift_right;
    }
    return s.str();
}
struct Fixture {
 std::shared_ptr<const GenomeReferenceData> ref;std::shared_ptr<const SuffixArrayIndex> index;std::shared_ptr<const KrinonSearchExtension> ext;
 std::vector<std::uint8_t> physical;std::string text,negative;
};
Fixture build(const std::filesystem::path& dir){
 std::filesystem::create_directories(dir);std::mt19937 rng(711);std::string text(5000,'A');for(auto& c:text)c="ACGT"[rng()%4];
 const auto query=text.substr(1000,90);text.replace(1700,90,query);text[1789]=text[1789]=='A'?'C':'A';text.replace(200,30,query.substr(0,30));text.replace(400,30,query.substr(30,30));text.replace(600,30,query.substr(60,30));
 // Near-equal secondary and long identical suffixes exercise singleton guards.
 text.replace(2500,280,text.substr(3000,280));text[2779]=text[2779]=='A'?'C':'A';text.replace(3500,280,std::string(280,'A'));text[3900]='N';
 text.replace(230,2,"GT");text.replace(398,2,"AG");text.replace(430,2,"GT");text.replace(598,2,"AG");
 require(text.substr(230,2)=="GT"&&text.substr(398,2)=="AG"&&text.substr(430,2)=="GT"&&text.substr(598,2)=="AG","fixture actual motifs");
 require(text.substr(200,30)==query.substr(0,30)&&text.substr(400,30)==query.substr(30,30)&&text.substr(600,30)==query.substr(60,30),"fixture exon copies");
 require(query[29]=='A'&&query[30]=='C'&&query[59]=='T'&&query[60]=='T',"proved split0 query boundary premises");
 {std::ofstream out(dir/"ref.fa");out<<">chr1\n"<<text<<"\n>chr2\n"<<text.substr(4200,320)<<'\n';}
 GenomeReferenceService service;auto built=checked(service.buildBase({{dir/"ref.fa"},dir,{"krinon-reference-v1",1,{{"genomeChrBinNbits",{},{"8"},"test"}}}}));auto ref=std::static_pointer_cast<const GenomeReferenceData>(built.lease);
 std::vector<SjdbEntry> js;for(auto [left,right]:{std::pair{230,400},std::pair{430,600}}){SjdbEntry j{};j.id={js.size()};j.lookup_intron=j.reported_intron={{std::uint64_t(left)},{std::uint64_t(right)}};j.donor_sequence_begin={std::uint64_t(left-16)};j.acceptor_sequence_begin={std::uint64_t(right)};j.strand=Strand::Plus;j.motif=Motif::GT_AG;js.push_back(j);}
 for(unsigned n=0;n<js.size();++n){const auto& j=js[n];const auto left=230+200*n,right=400+200*n;require(j.lookup_intron.begin.value==left&&j.lookup_intron.end.value==right&&j.reported_intron.begin.value==left&&j.reported_intron.end.value==right&&!j.shift_left&&!j.shift_right&&text.substr(left,2)=="GT"&&text.substr(right-2,2)=="AG","fixture annotation/actual motif consistency");}
 ref=std::make_shared<GenomeReferenceData>(ref->storageLease(),js,makeSyntheticJunctionSequence(js,ref->storage().forward,16),16);
 SuffixArrayIndexBackend backend;auto idx=std::static_pointer_cast<const SuffixArrayIndex>(checked(backend.build({"krinon-sa",dir/"index.sa",{"krinon-sa-v3",3,{{"genomeSAindexNbases",{},{"4"},"test"}}}},ref)));
 KrinonExtensionBackend extension({4,16});auto ext=std::static_pointer_cast<const KrinonSearchExtension>(checked(extension.build({},idx,ref)));
 auto physical=makeStarPhysicalSequence(*ref,0);return {ref,idx,ext,{physical.begin(),physical.end()},text,query};
}
std::string bases(std::span<const BaseCode> q){std::string s;for(auto x:q)s+="ACGTN"[std::min(4u,unsigned(x))];return s;}
std::string rc(std::string s){std::reverse(s.begin(),s.end());for(auto& c:s)c=c=='A'?'T':c=='C'?'G':c=='G'?'C':c=='T'?'A':c;return s;}
std::vector<std::uint64_t> brute(const Fixture& f,std::span<const BaseCode> query){std::vector<std::uint64_t> ranks;for(std::uint64_t rank=0;rank<f.index->suffixArray().size();++rank){const auto p=f.index->suffixArray()[rank];if(query.size()<=f.physical.size()-p&&std::equal(query.begin(),query.end(),f.physical.begin()+p,[](BaseCode a,std::uint8_t b){return unsigned(a)==b;}))ranks.push_back(rank);}return ranks;}
void searchOracle(const Fixture& f){
 std::vector<std::string> queries{f.negative,rc(f.negative),std::string(80,'A'),"ACGTACGTACGT","NNNNNNNNNNNN",f.text.substr(3895,20),bases(f.ref->synthetic().first(32))};
 for(auto L:{1u,5u,11u,12u,13u,50u,150u,255u,256u})for(auto start:{0u,700u,2500u,3000u,3500u}){queries.push_back(f.text.substr(start,L));queries.push_back(rc(queries.back()));}
 std::mt19937 rng(91);for(unsigned n=0;n<220;++n){auto q=f.text.substr(rng()%4000,12+rng()%240);if(n%3==0)q[rng()%q.size()]='N';if(n%5==0)q[rng()%q.size()]='A';queries.push_back(q);}
 unsigned checks=0,hits=0;
 for(auto cap:{0u,1u,10000u})for(auto seedcap:{0u,1000u}){
  auto config=defaultStarSeedConfig();config.seedMultimapNmax=cap;config.seedPerReadNmax=seedcap;KrinonSeedSearch kernel(f.index,f.ref,f.ext,config);SuffixSeedSearchResult a,b;
  for(const auto& q:queries){auto read=prepareSingleFastq("@read",q,std::string(q.size(),'I'),checks++);FullUniqueProbe probe;probe.profile=true;
   const auto sa=kernel.search(read.mapping.view(),a),sb=kernel.searchFullUnique(read.mapping.view(),b,probe);
   require(statusText(sa)==statusText(sb)&&seedSnapshot(a)==seedSnapshot(b),"continuation full fields/failure differ");
   require(probe.initial_queries<=1,"initial query repeated");
   if(probe.hit){++hits;const auto ranks=brute(f,read.mapping.view().encoded[0]);require(ranks.size()==1&&ranks[0]==probe.hit->rank,"independent SA full singleton differs");const auto& h=*probe.hit;require(h.length==q.size()&&h.physical==f.index->suffixArray()[h.rank],"raw interval metadata");
    const auto& chr=f.ref->storage().metadata.chromosomes[h.chromosome.value];require(h.genome_start.value>=chr.start.value&&h.genome_start.value+h.length<=chr.start.value+chr.length,"true chromosome interval");
    std::string actual=bases(f.ref->storage().forward.subspan(h.genome_start.value,h.length));if(h.orientation==Orientation::Reverse)actual=rc(actual);require(actual==q,"orientation/reference projection");
    FullUniqueProbe early;early.stop_on_hit=true;SuffixSeedSearchResult ignored;okay(kernel.searchFullUnique(read.mapping.view(),ignored,early));require(early.hit&&early.initial_queries==1,"terminal joint result");
   }
  }
 }
 require(hits>50,"fixture did not cover eligible singleton");
 auto input=prepareSingleFastq("@guard",f.text.substr(700,80),std::string(80,'I'),0).mapping.view();const auto config=defaultStarSeedConfig();
 for(unsigned i=0;i<16;++i){auto r=input;if(i<8){auto& c=r.mates[0].clipping;std::uint64_t* fields[]={&c.fixed_5p,&c.fixed_3p,&c.adapter_5p,&c.adapter_3p,&c.after_adapter_5p,&c.after_adapter_3p,&c.total_5p,&c.total_3p};*fields[i]=1;}else if(i==8)r.revert_strand=true;else if(i==9)++r.budget.biological_bases;else if(i==10)++r.budget.legacy_original_pair_length;else if(i==11)r.mates[0].reverse_complemented_in_combined=true;else if(i==12)r.mates[0].combined_forward_interval.begin.value=1;else if(i==13)++r.mates[0].original_length;else if(i==14)r.mates.push_back(r.mates[0]);else r.budget.mismatch_limit=81;require(fullUniqueReadGuard(r,config)!=FullUniqueReason::NoQuery,"read shape guard missed");}
 FullUniqueHit h;const auto R=f.ref->storage().forward.size();for(auto p:{R,R+19,2*R+20,2*R+39,2*R+40})require(projectFullUnique(*f.ref,p,20,h)!=FullUniqueReason::Eligible,"gap/synthetic accepted");
 const auto& chr=f.ref->storage().metadata.chromosomes[0];require(projectFullUnique(*f.ref,chr.start.value+chr.length-19,20,h)==FullUniqueReason::Chromosome,"cross chromosome end accepted");
 std::cout<<"continuation="<<checks<<" independent_singletons="<<hits<<'\n';
}
struct OneSearch:ISuffixSeedSearch {FullUniqueHit hit;explicit OneSearch(FullUniqueHit h):hit(h){}Status search(const MappingRead& r,SuffixSeedSearchResult& out)const override{out={};out.splits.push_back({{{0},{hit.length}},MateId::First});out.pieces.push_back({0,hit.length,0,1,hit.rank,hit.rank,0});out.counters={1,1,0,0,0,hit.length,hit.length};return std::monostate{};}};
std::string windowSnapshot(const WindowBatch& b){std::ostringstream s;s<<b.generation.value<<':'<<b.markers.normal_early_stop<<':'<<b.markers.legacy_map_marker;for(const auto& w:b.windows){s<<'W'<<w.id.value<<','<<w.chromosome.value<<','<<unsigned(w.orientation)<<','<<w.first_bin.value<<','<<w.last_bin_inclusive.value<<','<<w.alive<<','<<w.minimum_recordable_length<<','<<w.last_anchor.value_or(UINT64_MAX);for(const auto& x:w.seeds)s<<'S'<<x.read_start.value<<','<<x.genome_start.value<<','<<x.length<<','<<x.repeat_count<<','<<x.anchor<<','<<unsigned(x.mate)<<','<<x.sjdb.encoded();}return s.str();}
std::vector<std::byte> sam(const PreparedSingleRead& read,const CandidateSet& c,const Fixture& f,const SingleStitchConfig& stitch,LegacyRandomState& rng){auto select=makeStarAlignmentSelector();SelectionResult selected;okay(select->select(read.mapping.view(),c,defaultStarSelectionConfig(),rng,selected));auto filter=checked(filterRead(read.mapping.view(),c,selected,defaultStarReadFilterConfig()));auto projector=makeStarSingleSamProjector();auto ws=checked(projector->createWorkspace(defaultStarSamConfig(),{650,1024,20,10000,255},{UINT64_MAX,128}));auto out=checked(projector->projectSingle(read,c,selected,filter,f.ref->view(),defaultStarSamConfig(),defaultStarSelectionConfig(),stitch,*ws));return checked(encodeSam(read.original.id,out)).sam;}
std::string samText(const std::vector<std::byte>& bytes){return {reinterpret_cast<const char*>(bytes.data()),bytes.size()};}
std::vector<std::string> samLines(const std::string& text){std::vector<std::string> lines;std::istringstream in(text);for(std::string line;std::getline(in,line);)if(!line.empty())lines.push_back(line);std::sort(lines.begin(),lines.end());return lines;}
std::vector<std::string> columns(const std::string& line){std::vector<std::string> out;std::istringstream in(line);for(std::string f;std::getline(in,f,'\t');)out.push_back(f);return out;}
int tag(const std::vector<std::string>& row,std::string_view name){for(const auto& x:row)if(x.starts_with(name))return std::stoi(x.substr(name.size()));throw std::runtime_error("missing expected SAM tag");}
void naturalNegative(const PreparedSingleRead& read,const CandidateSet& baseline,const CandidateSet& fast,const Fixture& f,const SingleStitchConfig& stitch){
 LegacyRandomState r{std::mt19937(41),{}},q=r;const auto bs=samText(sam(read,baseline,f,stitch,r)),fs=samText(sam(read,fast,f,stitch,q));const auto bl=samLines(bs),fl=samLines(fs);
 std::cout<<"NATURAL_NEGATIVE baseline_candidates="<<candidateSnapshot(baseline)<<"\nfast_candidates="<<candidateSnapshot(fast)<<"\nbaseline_SAM_begin\n"<<bs<<"baseline_SAM_end\nfast_SAM_begin\n"<<fs<<"fast_SAM_end\n"<<std::flush;
 require(bl!=fl,"natural negative full SAM multiset must differ");require(fl.size()==1,"natural fast must output only full candidate");bool full=false,copy=false;std::vector<int> his;
 const auto mapq=bl.size()>=5?0:bl.size()>=3?1:bl.size()==2?3:255;
 for(const auto& line:bl){const auto c=columns(line);require(c.size()>=15,"natural SAM fields");require(tag(c,"NH:i:")==int(bl.size())&&std::stoi(c[4])==mapq,"natural actual NH/MAPQ");his.push_back(tag(c,"HI:i:"));if(c[2]=="chr1"&&c[3]=="1001"&&c[5]=="90M"){require(tag(c,"AS:i:")==88&&tag(c,"nM:i:")==0,"natural full AS/nM");full=true;}if(c[2]=="chr1"&&c[3]=="1701"&&c[5]=="89M1S"){require(tag(c,"AS:i:")==87&&tag(c,"nM:i:")==0,"natural secondary AS/nM");copy=true;}}
 std::sort(his.begin(),his.end());for(unsigned i=0;i<his.size();++i)require(his[i]==int(i+1),"natural HI range");require(full&&copy,"natural exact and near-equal secondary records missing");
 const auto c=columns(fl[0]);require(c[2]=="chr1"&&c[3]=="1001"&&c[5]=="90M"&&c[4]=="255"&&tag(c,"AS:i:")==88&&tag(c,"nM:i:")==0&&tag(c,"NH:i:")==1&&tag(c,"HI:i:")==1,"natural fast complete SAM semantics");
 SelectionResult selected;okay(makeStarAlignmentSelector()->select(read.mapping.view(),baseline,defaultStarSelectionConfig(),r,selected));std::cout<<"NATURAL_NEGATIVE baseline_record_count="<<bl.size()<<" selection_candidate_count="<<selected.candidate_count<<" fast_record_count="<<fl.size()<<'\n';require(selected.candidate_count==bl.size(),"natural selection count/full SAM multiplicity");
}
// Fixture-only delay guarantees the unchanged 32us admission threshold is
// exercised on a tiny native reference. It makes no performance prediction.
class DelayedTrace final:public ISingleReadPipeline {
 std::shared_ptr<const ISingleReadPipeline> inner_;
public:explicit DelayedTrace(std::shared_ptr<const ISingleReadPipeline> p):inner_(std::move(p)){}
 std::string_view backendId()const noexcept override{return "native-fixture-delay";}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b)const override{return inner_->createWorkspace(b);}
 Result<FragmentEffects> computeSingle(PreparedSingleRead&& r,StageWorkspace& w,LegacyRandomState& rng)const override{return inner_->computeSingle(std::move(r),w,rng);}
 Result<SingleReadComputation> traceSingle(PreparedSingleRead&& r,StageWorkspace& w,LegacyRandomState& rng)const override{auto t=std::chrono::steady_clock::now();while(std::chrono::steady_clock::now()-t<std::chrono::microseconds(100)){}return inner_->traceSingle(std::move(r),w,rng);}
};
void mapperOracle(const Fixture& f){
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::BackendNative,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<KrinonSeedSearch>(f.index,f.ref,f.ext,plan->compatibility_policy),"krinon-seed-v1");
 auto window=checked(makeKrinonWindowBuilder(f.ref));auto stitch=checked(testedKrinonStitcher(f.ref));const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);
 SingleCandidateMappingConfig c{{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0},defaultStarSingleStitchConfig(),defaultStarScoreConfig(),{650,1024,20,10000,255}};
 auto bound=checked(makeFullUniqueMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),true));auto mapper=std::dynamic_pointer_cast<const FullUniqueMapper>(bound);require(bool(mapper),"supported binding rejected");auto old=checked(composeSingleCandidateMapper(f.ref,finder,window,stitch,c));auto a=checked(mapper->createWorkspace({UINT64_MAX,128})),b=checked(old->createWorkspace({UINT64_MAX,128}));
 auto window_ws=checked(window->createWorkspace(c.window,f.ref->view(),c.limits,{UINT64_MAX,128}));auto stitch_ws=checked(stitch->createWorkspace(c.stitch,c.score,f.ref->view(),c.limits,{UINT64_MAX,128}));
 std::vector<std::string> queries{f.negative,rc(f.negative),f.text.substr(700,80),rc(f.text.substr(700,80)),std::string(80,'A'),f.text.substr(3900,80),bases(f.ref->synthetic().first(32)),f.text.substr(700,255),f.text.substr(700,256)};
 auto normal=std::dynamic_pointer_cast<const FullUniqueMapper>(checked(makeFullUniqueMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),true,FullUniqueMode::Normal)));
 auto measuredLegacy=std::dynamic_pointer_cast<const FullUniqueMapper>(checked(makeFullUniqueMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),true,FullUniqueMode::Legacy)));
 auto nw=checked(normal->createWorkspace({UINT64_MAX,128})),lw=checked(measuredLegacy->createWorkspace({UINT64_MAX,128}));
 unsigned divergent=0;std::vector<std::string> expected,expectedNormal;
 for(unsigned i=0;i<queries.size();++i){auto read=prepareSingleFastq("@name"+std::to_string(i),queries[i],std::string(queries[i].size(),'I'),i);CandidateSet baseline,fast,legacy;FullUniqueAudit audit;okay(mapper->mapShadow(read.mapping,*a,baseline,fast,audit));okay(old->mapSingle(read.mapping,*b,legacy));require(candidateSnapshot(baseline)==candidateSnapshot(legacy),"shadow baseline candidate mismatch");expected.push_back(candidateSnapshot(baseline));expectedNormal.push_back(candidateSnapshot(audit.probe.hit?fast:baseline));
 CandidateSet actual,measured,legacyMeasured;FullUniqueAudit normalAudit,legacyAudit;
 okay(normal->mapSingle(read.mapping,*nw,actual));okay(normal->mapMeasured(read.mapping,*nw,measured,normalAudit));okay(measuredLegacy->mapMeasured(read.mapping,*lw,legacyMeasured,legacyAudit));
 require(candidateSnapshot(actual)==expectedNormal.back()&&candidateSnapshot(measured)==expectedNormal.back(),"normal must equal shadow hypothetical all fields");require(candidateSnapshot(legacyMeasured)==expected.back(),"measured legacy differs from original mapper");require(bool(normalAudit.probe.hit)==bool(audit.probe.hit),"normal qualification differs");
 if(!audit.probe.hit)continue;
  auto single=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<OneSearch>(*audit.probe.hit),"one-oracle");auto sw=checked(single->createWorkspace(c.limits,{UINT64_MAX,128}));SeedBatch seeds;okay(single->find(read.mapping.view(),*sw,seeds));WindowBatch want,got;okay(window->build(read.mapping.view(),seeds,f.ref->view(),c.window,*window_ws,want));okay(makeFullUniqueWindow(*audit.probe.hit,*f.ref,c.window,got));require(windowSnapshot(want)==windowSnapshot(got),"single-window fields differ");CandidateSet one;okay(stitch->stitchSingle(read.mapping,want,f.ref->view(),c.stitch,c.score,*stitch_ws,one));require(candidateSnapshot(one)==candidateSnapshot(fast),"single candidate full metadata differ");require(fast.candidates.size()==1&&fast.candidates[0].metrics.score<int(queries[i].size()),"log score penalty lost");LegacyRandomState r1{std::mt19937(41),{}},r2=r1;auto before=r1;require(sam(read,one,f,c.stitch,r1)==sam(read,fast,f,c.stitch,r2),"selector/SAM differs");require(r1.engine==before.engine&&r2.engine==before.engine&&r1.uniform_0_1.param()==before.uniform_0_1.param()&&r2.uniform_0_1.param()==before.uniform_0_1.param(),"Old_2.4 consumed RNG");if(candidateSnapshot(fast)!=candidateSnapshot(baseline))++divergent;if(i==0)naturalNegative(read,baseline,fast,f,c.stitch);
 }
 require(divergent>0,"negative approximate example missing");
 // The default stride of the 90nt negative read is 45, so 30nt internal
 // exons need an independent supplied-seed fixture to expose this alternative.
 auto negative=prepareSingleFastq("@multi-junction",f.negative,std::string(90,'I'),0);
 FullUniqueProbe probe;KrinonSeedSearch raw(f.index,f.ref,f.ext,defaultStarSeedConfig());SuffixSeedSearchResult scratch;okay(raw.searchFullUnique(negative.mapping.view(),scratch,probe));require(bool(probe.hit),"negative multi-junction read must be raw full unique");
 require(brute(f,negative.mapping.view().encoded[0]).size()==1,"supplied-seed negative independent raw full singleton");
 WindowBatch three;okay(makeFullUniqueWindow(*probe.hit,*f.ref,c.window,three));auto& supplied=three.windows[0];supplied.seeds.clear();
 for(unsigned n=0;n<3;++n){const auto count=brute(f,std::span(negative.mapping.view().encoded[0]).subspan(30*n,30)).size();const auto anchor=count<=c.window.winAnchorMultimapNmax;require(count>0&&anchor,"supplied exon actual multiplicity/anchor");supplied.seeds.push_back({{30*n},{200+200*n},30,count,anchor,MateId::First,{}});std::cout<<"SUPPLIED_EXON read="<<30*n<<" genome="<<200+200*n<<" count="<<count<<" anchor="<<anchor<<'\n';}
 require(supplied.chromosome.value==0&&supplied.orientation==Orientation::Forward&&!supplied.last_anchor&&!three.markers.normal_early_stop&&(supplied.first_bin.value<<c.window.winBinNbits)<=200&&((supplied.last_bin_inclusive.value+1)<<c.window.winBinNbits)>=630,"supplied window geometry/markers");
 CandidateSet alternative;okay(stitch->stitchSingle(negative.mapping,three,f.ref->view(),c.stitch,c.score,*stitch_ws,alternative));
 WindowBatch single;okay(makeFullUniqueWindow(*probe.hit,*f.ref,c.window,single));CandidateSet exact;okay(stitch->stitchSingle(negative.mapping,single,f.ref->view(),c.stitch,c.score,*stitch_ws,exact));
 std::cout<<"SUPPLIED_SEED_NEGATIVE actual_motifs="<<f.text.substr(230,2)<<'/'<<f.text.substr(398,2)<<','<<f.text.substr(430,2)<<'/'<<f.text.substr(598,2)<<" introns=[230,400),[430,600) theoretical_contiguous=90-2=88 theoretical_spliced=90+4-2=92\nalternative="<<candidateSnapshot(alternative)<<"\nexact="<<candidateSnapshot(exact)<<'\n'<<std::flush;
 require(bool(alternative.best),"supplied-seed alternative best absent");require(bool(exact.best),"supplied-seed exact best absent");
 const auto& alt=alternative.candidates[alternative.best->value];const auto& cont=exact.candidates[exact.best->value];
 LegacyRandomState rr{std::mt19937(41),{}},ss=rr;const auto altSam=samText(sam(negative,alternative,f,c.stitch,rr)),exactSam=samText(sam(negative,exact,f,c.stitch,ss));std::cout<<"supplied_alternative_SAM_begin\n"<<altSam<<"supplied_alternative_SAM_end\nexact_SAM_begin\n"<<exactSam<<"exact_SAM_end\n"<<std::flush;
 require(alt.boundaries.size()==2&&alt.blocks.size()==3,"supplied-seed expected two boundaries/three blocks");require(alt.metrics.score==92&&cont.metrics.score==88&&alt.metrics.score>cont.metrics.score,"supplied-seed exact score92 > score88");require(alt.metrics.matches==90&&alt.metrics.mismatches==0&&alt.metrics.mapped_length==90,"supplied-seed matching metrics");
 for(unsigned n=0;n<3;++n){const auto& b=alt.blocks[n];require(b.read_start.value==30*n&&b.genome_start.value==200+200*n&&b.length==30&&!b.sjdb,"supplied-seed exact ordinary genomic blocks");}
 for(const auto& b:alt.boundaries)require(b.kind==BoundaryKind::Intron&&b.motif==Motif::GT_AG&&b.annotation==1&&b.strand==Strand::Plus&&!b.shift_left&&!b.shift_right,"supplied-seed annotated GT_AG boundary");
 const auto records=samLines(altSam);require(records.size()==1,"supplied-seed unique selected record");const auto row=columns(records[0]);require(row[2]=="chr1"&&row[3]=="201"&&row[5]=="30M170N30M170N30M"&&tag(row,"AS:i:")==92&&tag(row,"nM:i:")==0,"supplied-seed projected SAM coordinates/CIGAR/AS/nM");

 for(unsigned k=0;k<5;++k){auto altered=c;auto selection=defaultStarSelectionConfig();bool se=true;if(k==0)se=false;if(k==1)selection.outMultimapperOrder="Random";if(k==2)altered.stitch.force_end_extension[0]=true;if(k==3)altered.score.sjdbScore=3;if(k==4)altered.window.seedPerWindowNmax=49;require(!std::dynamic_pointer_cast<const FullUniqueMapper>(checked(makeFullUniqueMapper(f.ref,finder,window,stitch,altered,selection,se,FullUniqueMode::Normal))),"unsupported configuration did not fallback");}
 auto limited=checked(mapper->createWorkspace({32ULL<<20,128}));auto read=prepareSingleFastq("@budget",queries[2],std::string(queries[2].size(),'J'),1);CandidateSet x,y;FullUniqueAudit au;okay(mapper->mapShadow(read.mapping,*limited,x,y,au));require(!au.probe.hit,"nondefault workspace fast path");auto normalLimited=checked(normal->createWorkspace({32ULL<<20,128}));CandidateSet normalBudget;okay(normal->mapMeasured(read.mapping,*normalLimited,normalBudget,au));require(!au.probe.hit&&candidateSnapshot(normalBudget)==candidateSnapshot(x),"normal nondefault budget must preserve baseline");
 std::atomic<bool> failed=false;std::vector<std::thread> threads;for(unsigned t=0;t<32;++t)threads.emplace_back([&]{try{auto ws=checked(mapper->createWorkspace({UINT64_MAX,128}));auto normalWs=checked(normal->createWorkspace({UINT64_MAX,128}));for(unsigned i=0;i<queries.size();++i){auto r=prepareSingleFastq("@other",queries[i],std::string(queries[i].size(),'!'),i);CandidateSet base,fast;FullUniqueAudit audit;okay(mapper->mapShadow(r.mapping,*ws,base,fast,audit));if(candidateSnapshot(base)!=expected[i])failed=true;CandidateSet normalOut;okay(normal->mapSingle(r.mapping,*normalWs,normalOut));if(candidateSnapshot(normalOut)!=expectedNormal[i])failed=true;}}catch(...){failed=true;}});for(auto& t:threads)t.join();require(!failed,"32-thread shared mapper differs");std::cout<<"single-window/candidate/SAM oracle; approximate differing cases="<<divergent<<"; 32 workers passed\n";
 const SinglePipelineConfig pcfg{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),c.stitch,c.limits};auto projector=makeStarSingleSamProjector();auto original=checked(composeSinglePipeline(f.ref,{normal,makeStarAlignmentSelector(),projector},pcfg));auto delayed=std::make_shared<DelayedTrace>(original);auto resolved=std::make_shared<ResolvedReusePipeline>(delayed,f.ref,projector,pcfg,ResolvedReuseConfig{ResolvedReuseMode::Shadow,{1,16,1<<20,UINT64_MAX},{}});auto pw=checked(original->createWorkspace({UINT64_MAX,128})),rw=checked(resolved->createWorkspace({UINT64_MAX,128}));LegacyRandomState native_rng{},reuse_rng{};
 for(unsigned repeat=0;repeat<3;++repeat)for(unsigned i=0;i<queries.size();++i){auto make=[&]{return prepareSingleFastq("@native"+std::to_string(i),queries[i],std::string(queries[i].size(),char('I'+repeat)),repeat*100+i);};auto fresh=checked(original->computeSingle(make(),*pw,native_rng));auto reused=checked(resolved->computeSingle(make(),*rw,reuse_rng));require(resolved_detail::equalEffects(fresh,reused)&&native_rng.engine==reuse_rng.engine,"actual native resolved full effects/RNG differ");}
 std::cout<<"actual native17 pipeline resolved shadow full-effects passed\n";

}
}
int main(){try{const auto dir=std::filesystem::temp_directory_path()/"krinon-full-unique-test";auto f=build(dir);searchOracle(f);mapperOracle(f);std::cout<<"full unique tests passed\n";}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
