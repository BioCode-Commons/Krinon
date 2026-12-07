#include "../../runtime/reference_service.hpp"
#include "../../reference/synthetic_junction.hpp"
#include "../../index/krinon_fmd_extension.hpp"
#include "../../index/krinon_tail_extension.hpp"
#include "../../index/physical_sequence.hpp"
#include "../../common/sha256.hpp"
#include "../../seed_search/krinon_fmd_search.hpp"
#include "../../seed_search/krinon_search.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/mapping_backends.hpp"
#include "../../reads/fastq_prepare.hpp"
#include <thread>
#include <atomic>
#include <sstream>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <unistd.h>
namespace krinon::star2711b {
struct KrinonFmdSearchTestAccess {
 static auto query(const KrinonFmdSeedSearch& s,std::span<const BaseCode> q,std::span<SuffixSeedPrefix> p={},std::uint64_t stride=0){
  auto m=s.longest(q,p,stride);return std::array<std::uint64_t,3>{m.length,m.suffixes.begin,m.suffixes.end};}
 static void prepare(const KrinonFmdSeedSearch& s,std::span<const BaseCode> q,std::uint64_t stride,std::span<SuffixSeedPrefix> p){s.preparePrefixes(q,stride,p);}
 static void portable(KrinonFmdSeedSearch& s){s.popcnt_=false;}
 static void hybrid(KrinonFmdSeedSearch& s){s.hybrid_=true;}
 static void forward(KrinonFmdSeedSearch& s){s.forward_=true;}
};
}
using namespace krinon::star2711b;
namespace {
void require(bool ok,const std::string& msg){if(!ok)throw std::runtime_error(msg);}
template<class T>T checked(Result<T> r){if(auto* f=std::get_if<Failure>(&r))throw std::runtime_error(f->message);return std::get<T>(std::move(r));}
void okay(Status r){if(auto* f=std::get_if<Failure>(&r))throw std::runtime_error(f->message);}
struct Fixture {
 std::shared_ptr<const GenomeReferenceData> reference;
 std::shared_ptr<const SuffixArrayIndex> index;
 std::shared_ptr<const KrinonFmdExtension> fmd;
 std::shared_ptr<const KrinonSearchExtension> legacy;
 std::shared_ptr<const KrinonFmdJumpKeys> keys;
 std::filesystem::path directory;
 std::vector<std::uint8_t> physical;
};
Fixture build(const std::filesystem::path& dir,unsigned k,std::string sequence) {
 std::filesystem::create_directories(dir);{std::ofstream f(dir/"ref.fa");f<<">chr1\n"<<sequence<<'\n';}
 GenomeReferenceService service;
 auto ready=checked(service.buildBase(ReferenceBuildRequest{{dir/"ref.fa"},dir,BackendOptions{"krinon-reference-v1",1,{OptionProvenance{"genomeChrBinNbits",{},{"8"},"test"}}}}));
 auto reference=std::static_pointer_cast<const GenomeReferenceData>(ready.lease);
 std::vector<SjdbEntry> junctions;
 if(sequence!="NNNN"){SjdbEntry j{};j.id={0};j.lookup_intron=j.reported_intron={{216},{400}};j.donor_sequence_begin={200};j.acceptor_sequence_begin={400};junctions.push_back(j);}
 auto synthetic=makeSyntheticJunctionSequence(junctions,reference->storage().forward,16);
 reference=std::make_shared<GenomeReferenceData>(reference->storageLease(),junctions,synthetic,16);
 SuffixArrayIndexBackend backend;
 auto index=std::static_pointer_cast<const SuffixArrayIndex>(checked(backend.build({"krinon-sa",dir/"index.sa",BackendOptions{"krinon-sa-v3",3,{OptionProvenance{"genomeSAindexNbases",{},{"4"},"test"}}}},reference)));
 KrinonExtensionBackend old({k,16});auto ext=checked(old.build({},index,reference));okay(old.save(*ext,dir/krinon_search_extension_file));
 KrinonFmdExtensionBackend builder;
 okay(builder.convert(dir/krinon_search_extension_file,dir/krinon_fmd_extension_file,index,reference,3));
 okay(builder.convert(dir/krinon_search_extension_file,dir/"serial.ext",index,reference,1));
 auto bytes=[](auto p){std::ifstream in(p,std::ios::binary);return std::string(std::istreambuf_iterator<char>(in),{});};
 require(bytes(dir/krinon_fmd_extension_file)==bytes(dir/"serial.ext"),"parallel serialization differs");
 require(std::holds_alternative<Failure>(builder.convert(dir/krinon_search_extension_file,dir/krinon_fmd_extension_file,index,reference)),"overwrite accepted");
 auto fmd=std::static_pointer_cast<const KrinonFmdExtension>(checked(builder.load({"",dir/krinon_fmd_extension_file,{}},index,reference)));
 KrinonTailExtensionBackend tail;okay(tail.convert(dir/krinon_search_extension_file,dir/krinon_tail_extension_file,index,reference,2));
 auto keys=checked(KrinonFmdJumpKeys::load(dir/krinon_tail_extension_file,index,reference,k));
 const auto physical=makeStarPhysicalSequence(*reference,0);
 return {reference,index,fmd,std::static_pointer_cast<const KrinonSearchExtension>(ext),keys,dir,{physical.begin(),physical.end()}};
}
// Independent oracle scans original SA coordinates; no Occ, directory, LCP or old search.
SuffixInterval brute(const Fixture& f,const std::vector<unsigned>& query) {
 std::uint64_t first=f.index->suffixArray().size(),end=first;
 for(std::uint64_t rank=0;rank<f.index->suffixArray().size();++rank){auto pos=f.index->suffixArray()[rank];bool match=pos+query.size()<=f.physical.size();
  for(unsigned i=0;match && i<query.size();++i)match=f.physical[pos+i]==query[i];
  if(match){if(first==f.index->suffixArray().size())first=rank;end=rank+1;}}
 if(first==f.index->suffixArray().size())return {};
 for(auto rank=first;rank<end;++rank){auto pos=f.index->suffixArray()[rank];for(unsigned i=0;i<query.size();++i)require(f.physical[pos+i]==query[i],"noncontiguous canonical interval");}
 return {first,end};
}
void verify(const Fixture& f,unsigned maxLength) {
 const auto& ext=*f.fmd;const auto n=ext.suffixCount();std::array<std::uint64_t,4> counts{};
 for(std::uint64_t rank=0;rank<=n;++rank){const auto pair=detail::fmdRankPortable(ext.blocks(),rank,rank);
  require(pair.lower==counts && pair.upper==counts,"rank oracle mismatch at "+std::to_string(rank));
  if(rank<n){auto pos=f.index->suffixArray()[rank];if(pos && f.physical[pos-1]<4)++counts[f.physical[pos-1]];}}
 std::uint64_t tested=0;
 for(unsigned length=1;length<=maxLength;++length)for(std::uint64_t code=0;code<(1ULL<<(2*length));++code){
  std::vector<unsigned> query(length);auto value=code;for(unsigned i=length;i;--i){query[i-1]=value%4;value/=4;}
  auto bi=ext.single(query[0]);for(unsigned i=1;i<length && bi.count;++i){auto next=ext.extendPortable(bi,query[i]);
   if(detail::fmdHasPopcnt()){auto fast=ext.extendPopcnt(bi,query[i]);require(next.forward==fast.forward && next.reverse==fast.reverse && next.count==fast.count,"CPU kernels differ");}bi=next;}
  auto want=brute(f,query);require(bi.count==want.end-want.begin,"count formula mismatch code="+std::to_string(code)+" length="+std::to_string(length));
  if(bi.count){require(bi.forward==want.begin,"forward formula mismatch");std::vector<unsigned> rc;for(auto it=query.rbegin();it!=query.rend();++it)rc.push_back(*it^3);
   auto reverse=brute(f,rc);require(bi.reverse==reverse.begin && bi.count==reverse.end-reverse.begin,"RC formula mismatch");
   // Left extension is checked independently too; C is not BWT totals.
   const auto ranks=detail::fmdRankPortable(ext.blocks(),bi.forward,bi.forward+bi.count);
   for(unsigned a=0;a<4;++a){auto left=query;left.insert(left.begin(),a);const auto expected=brute(f,left);
    const auto lo=ext.c(a)+ranks.lower[a],hi=ext.c(a)+ranks.upper[a];
    require(hi-lo==expected.end-expected.begin && (hi==lo || lo==expected.begin),"left-extension formula mismatch");}}

  ++tested;
 }
 std::cout<<"brute bidirectional queries="<<tested<<" ranks="<<n<<'\n';
}
std::array<std::uint64_t,3> bruteLongest(const Fixture& f,std::span<const BaseCode> query) {
 std::uint64_t length=0,begin=0,end=0;
 for(std::uint64_t rank=0;rank<f.index->suffixArray().size();++rank){const auto pos=f.index->suffixArray()[rank];std::uint64_t match=0;
  while(match<query.size() && pos+match<f.physical.size() && static_cast<unsigned>(query[match])<4 && f.physical[pos+match]==static_cast<unsigned>(query[match]))++match;
  if(match>length){length=match;begin=rank;end=rank+1;}else if(match && match==length)end=rank+1;}
 return {length,begin,end};
}
void direct(const Fixture& f) {
 auto config=defaultStarSeedConfig();config.seedMultimapNmax=1;
 KrinonFmdSeedSearch search(f.index,f.reference,f.fmd,config),portable(f.index,f.reference,f.fmd,config);
 KrinonFmdSeedSearch hybrid(f.index,f.reference,f.fmd,config);KrinonFmdSearchTestAccess::hybrid(hybrid);
 KrinonFmdSeedSearch jump(f.index,f.reference,f.fmd,config,f.keys),jump_portable(f.index,f.reference,f.fmd,config,f.keys);KrinonFmdSearchTestAccess::portable(jump_portable);
 KrinonFmdSeedSearch forward(f.index,f.reference,f.fmd,config,f.keys),forward_portable(f.index,f.reference,f.fmd,config,f.keys);KrinonFmdSearchTestAccess::forward(forward);KrinonFmdSearchTestAccess::forward(forward_portable);KrinonFmdSearchTestAccess::portable(forward_portable);
 KrinonFmdSearchTestAccess::portable(portable);std::mt19937 rng(1521);std::uint64_t count=0;
 for(unsigned trial=0;trial<1800;++trial){const unsigned lengths[]={1,2,3,4,6,14,20,63,64,65,151,255,256,650,651,900};
  const auto n=lengths[trial%16];std::vector<BaseCode> q(n);const auto offset=rng()%f.physical.size();
  for(unsigned i=0;i<n;++i)q[i]=static_cast<BaseCode>(trial%4==0 ? rng()%4 : f.physical[(offset+i)%f.physical.size()]);
  if(trial%5==0)std::fill(q.begin(),q.end(),BaseCode::A);
  const auto want=bruteLongest(f,q);const auto got=KrinonFmdSearchTestAccess::query(search,q);const auto slow=KrinonFmdSearchTestAccess::query(portable,q);
  require(got==want && got==slow && KrinonFmdSearchTestAccess::query(hybrid,q)==want && KrinonFmdSearchTestAccess::query(jump,q)==want && KrinonFmdSearchTestAccess::query(jump_portable,q)==want && KrinonFmdSearchTestAccess::query(forward,q)==want && KrinonFmdSearchTestAccess::query(forward_portable,q)==want,"longest brute/portable/hybrid mismatch n="+std::to_string(n));
  if(trial%7==0){detail::FmdSearchStatistics stats;detail::FmdHybridStatistics probe;detail::fmdSearchStatistics=&stats;detail::fmdHybridStatistics=&probe;detail::fmdProbeFragment=trial;detail::fmdProbeCall=0;
   require(KrinonFmdSearchTestAccess::query(search,q)==want,"shadow changed result");detail::fmdSearchStatistics=nullptr;detail::fmdHybridStatistics=nullptr;}
  if(want[0]){const auto starts=std::min<unsigned>(7,n),stride=n/starts;std::vector<SuffixSeedPrefix> prefixes(starts);
   require(KrinonFmdSearchTestAccess::query(search,q,prefixes,stride)==want,"capture changed longest");
   KrinonFmdSearchTestAccess::prepare(search,q,stride,prefixes);
   std::vector<SuffixSeedPrefix> hybrid_prefixes(starts);require(KrinonFmdSearchTestAccess::query(hybrid,q,hybrid_prefixes,stride)==want,"hybrid capture changed longest");KrinonFmdSearchTestAccess::prepare(hybrid,q,stride,hybrid_prefixes);
   for(unsigned j=0;j<starts;++j)require(prefixes[j].length==hybrid_prefixes[j].length && prefixes[j].begin==hybrid_prefixes[j].begin && prefixes[j].end==hybrid_prefixes[j].end,"hybrid capture differs from pure rank");
   std::vector<SuffixSeedPrefix> jp(starts);require(KrinonFmdSearchTestAccess::query(jump,q,jp,stride)==want,"jump capture changed longest");KrinonFmdSearchTestAccess::prepare(jump,q,stride,jp);
   for(unsigned j=0;j<starts;++j)require(jp[j].length==prefixes[j].length && jp[j].begin==prefixes[j].begin && jp[j].end==prefixes[j].end,"jump captured prefix differs from brute");
   std::vector<SuffixSeedPrefix> fp(starts);require(KrinonFmdSearchTestAccess::query(forward,q,fp,stride)==want,"forward captured longest differs");KrinonFmdSearchTestAccess::prepare(forward,q,stride,fp);
   for(unsigned j=0;j<starts;++j)require(fp[j].length==prefixes[j].length && fp[j].begin==prefixes[j].begin && fp[j].end==prefixes[j].end,"forward captured prefixes differ");
   for(unsigned j=0;j<starts;++j){const auto requested=n-j*stride;auto prefixWant=bruteLongest(f,std::span(q).first(requested));
    const auto& got=prefixes[j];
    if(prefixWant[0]!=requested)require(got.length==0 && got.begin==0 && got.end==0,"absent requested prefix not empty");
    else require(got.length==requested && got.begin==prefixWant[1] && got.end==prefixWant[2],"prefix capture differs from brute");}}
  ++count;
 }
 std::cout<<"longest+captured prefixes brute queries="<<count<<'\n';
}
std::string pieces(const SuffixSeedSearchResult& r) {
 std::ostringstream o;o<<r.map_marker;
 for(const auto& s:r.splits)o<<':'<<s.read.begin.value<<','<<s.read.end.value<<','<<unsigned(s.mate);
 for(const auto& p:r.pieces)o<<'|'<<p.read_start<<','<<p.length<<','<<p.direction<<','<<p.multiplicity<<','<<p.sa_begin<<','<<p.sa_end<<','<<p.fragment;
 return o.str();
}
void reads(const Fixture& f) {
 std::vector<MappingRead> inputs;std::mt19937 rng(4811);std::string reference;
 for(auto c:f.reference->storage().forward)reference+="ACGTNN"[static_cast<unsigned>(c)];
 for(unsigned i=0;i<180;++i){auto length=12+rng()%180;auto offset=rng()%(reference.size()-length);auto q=reference.substr(offset,length);
  if(i%3==1)q[length/2]='N';if(i%3==2)q[length/2]="ACGT"[rng()%4];
  inputs.push_back(prepareSingleFastq("@single",q,std::string(length,'I'),inputs.size()).mapping.view());
  if(i%3==0)inputs.push_back(preparePairedFastq("@pair/1",q,std::string(length,'I'),"@pair/2",reference.substr(offset+1,length),std::string(length,'I'),inputs.size()).mapping.view());}
 for(unsigned mode=0;mode<6;++mode){auto config=defaultStarSeedConfig();config.seedSearchStartLmax=mode%2?7:50;
  const unsigned caps[]={0,1,2,100,10000,10000};config.seedMultimapNmax=caps[mode];if(mode==5)config.seedPerReadNmax=1;
  KrinonFmdSeedSearch search(f.index,f.reference,f.fmd,config);KrinonSeedSearch old(f.index,f.reference,f.legacy,config);
  KrinonFmdSeedSearch hybrid(f.index,f.reference,f.fmd,config);KrinonFmdSearchTestAccess::hybrid(hybrid);
  KrinonFmdSeedSearch jump(f.index,f.reference,f.fmd,config,f.keys);
  KrinonFmdSeedSearch forward(f.index,f.reference,f.fmd,config,f.keys);KrinonFmdSearchTestAccess::forward(forward);
  SuffixSeedSearchResult a,b,c,d,e;detail::FmdSearchStatistics stats;detail::fmdSearchStatistics=&stats;
  std::vector<std::string> snapshots;
  for(const auto& input:inputs){const auto actual=search.search(input,a),legacy=old.search(input,b);
   const auto hybrid_status=hybrid.search(input,c);
   require(jump.search(input,d).index()==actual.index() && pieces(d)==pieces(a),"jump SE/PE output differs");
   require(actual.index()==hybrid_status.index() && pieces(a)==pieces(c),"pure/hybrid read output differs");
   require(forward.search(input,e).index()==actual.index() && pieces(e)==pieces(a),"forward full SE/PE output differs");
   const auto& z=e.counters;require(a.counters.all_alignments==z.all_alignments && a.counters.min_multimaps==z.min_multimaps && a.counters.min_multimap_length==z.min_multimap_length && a.counters.max_unique_length==z.max_unique_length,"forward SE/PE counters differ");
   const auto& x=a.counters;const auto& y=c.counters;require(x.all_alignments==y.all_alignments && x.unique_alignments==y.unique_alignments && x.multiple_alignments==y.multiple_alignments && x.min_multimaps==y.min_multimaps && x.min_multimap_length==y.min_multimap_length && x.max_unique_length==y.max_unique_length && x.no_good_piece_length==y.no_good_piece_length,"pure/hybrid counters differ");
   require(actual.index()==legacy.index(),"read status mismatch");require(pieces(a)==pieces(b),"retained native piece/order/coords mismatch");
   for(const auto& piece:a.pieces){const auto origin=piece.direction ? input.budget.legacy_Lread-piece.read_start-piece.length : piece.read_start;
    auto query=std::span(input.encoded[piece.direction ? 2 : 0]).subspan(origin,piece.length);const auto want=bruteLongest(f,query);
    require(want[0]==piece.length && want[1]==piece.sa_begin && want[2]==piece.sa_end+1 && want[2]-want[1]==piece.multiplicity,"retained piece fails full brute occurrence oracle");}
   snapshots.push_back(pieces(a));}
  detail::fmdSearchStatistics=nullptr;require(stats.calls && stats.lcp_checks==0,"missing statistics or LCP read");
  if(mode==0 || mode==4){std::atomic<bool> failed=false;std::vector<std::thread> threads;
   for(unsigned t=0;t<4;++t)threads.emplace_back([&]{SuffixSeedSearchResult out;for(unsigned i=0;i<inputs.size();++i){hybrid.search(inputs[i],out);if(pieces(out)!=snapshots[i])failed=true;jump.search(inputs[i],out);if(pieces(out)!=snapshots[i])failed=true;forward.search(inputs[i],out);if(pieces(out)!=snapshots[i])failed=true;}});
   for(auto& t:threads)t.join();require(!failed,"shared search differs across threads");}
 }
 auto config=defaultStarSeedConfig();config.seedSearchLmax=20;
 auto plan=std::make_shared<SeedSearchPlan>();plan->compatibility_policy=config;
 ::setenv("KRINON_SEED_LOOKUP","fmd",1);::setenv("KRINON_SEED_GENOME","byte",1);
 // Capped fallback must succeed even with the FMD file absent.
 std::filesystem::rename(f.directory/krinon_fmd_extension_file,f.directory/"hidden.ext");
 checked(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan));
 plan->compatibility_policy.seedSearchLmax=0;
 require(std::holds_alternative<Failure>(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan)),"missing uncapped FMD silently fell back");
 std::filesystem::rename(f.directory/"hidden.ext",f.directory/krinon_fmd_extension_file);
 ::setenv("KRINON_FMD_SEARCH","hybrid",1);
 checked(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan));
 ::setenv("KRINON_FMD_SEARCH","jump8",1);
 checked(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan));
 std::filesystem::rename(f.directory/krinon_tail_extension_file,f.directory/"hidden-tail.ext");
 require(std::holds_alternative<Failure>(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan)),"missing jump keys silently fell back");
 std::filesystem::rename(f.directory/"hidden-tail.ext",f.directory/krinon_tail_extension_file);
 ::setenv("KRINON_FMD_SEARCH","forward-key",1);
 checked(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan));
 ::setenv("KRINON_FMD_SEARCH","invalid",1);
 require(std::holds_alternative<Failure>(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan)),"invalid FMD search mode accepted");
 ::unsetenv("KRINON_FMD_SEARCH");
 ::unsetenv("KRINON_SEED_LOOKUP");::unsetenv("KRINON_SEED_GENOME");
 std::cout<<"read cases="<<inputs.size()*6<<" with SE/PE, caps, capacity, shared threads and binding\n";
}
void junctionDelivery(const Fixture& f) {
 std::string q;for(unsigned i=0;i<32;++i)q+="ACGT"[static_cast<unsigned>(f.reference->synthetic()[i])];
 std::string rc;for(auto i=q.rbegin();i!=q.rend();++i)rc+="TGCA"[std::string("ACGT").find(*i)];
 auto input=preparePairedFastq("@sj/1","NN"+q,std::string(34,'I'),"@sj/2",rc+"NN",std::string(34,'I'),1).mapping.view();
 auto plan=std::make_shared<SeedSearchPlan>();plan->compatibility_policy=defaultStarSeedConfig();
 plan->delivery={SeedContract::AlternativeStrategy,HitOrder::BackendNative,true,true,true,1,"filtered-fmd-test"};
 auto hybrid_search=std::make_unique<KrinonFmdSeedSearch>(f.index,f.reference,f.fmd,plan->compatibility_policy,f.keys);KrinonFmdSearchTestAccess::hybrid(*hybrid_search);
 auto modern=makeSuffixSeedFinder(f.index,f.reference,plan,std::move(hybrid_search),"fmd-test");
 auto legacy=makeSuffixSeedFinder(f.index,f.reference,plan,std::make_unique<KrinonSeedSearch>(f.index,f.reference,f.legacy,plan->compatibility_policy),"legacy-test");
 auto forward_search=std::make_unique<KrinonFmdSeedSearch>(f.index,f.reference,f.fmd,plan->compatibility_policy,f.keys);KrinonFmdSearchTestAccess::forward(*forward_search);
 auto forward=makeSuffixSeedFinder(f.index,f.reference,plan,std::move(forward_search),"forward-test");
 auto a=checked(modern->createWorkspace({},{})),b=checked(legacy->createWorkspace({},{})),c=checked(forward->createWorkspace({},{}));SeedBatch actual,expected,forward_actual;
 okay(modern->find(input,*a,actual));okay(legacy->find(input,*b,expected));unsigned junctionBlocks=0,mates=0,orientations=0;
 auto snapshot=[&](const SeedBatch& batch,bool check){std::ostringstream out;
  for(const auto& seed:batch.seeds){out<<'|'<<seed.read.begin.value<<','<<seed.read.end.value<<','<<unsigned(seed.mate)<<','<<seed.multiplicity.value;
   okay(batch.occurrences->visit(seed.occurrences,[&](const SeedHitView& hit){out<<':'<<hit.chromosome.value<<','<<unsigned(hit.orientation)<<','<<hit.visit_ordinal;
    for(const auto& block:hit.blocks){out<<';'<<block.read_start.value<<','<<block.genome_start.value<<','<<block.length<<','<<unsigned(block.mate)<<','<<(block.junction?block.junction->value:UINT64_MAX);
     if(check && block.junction){++junctionBlocks;mates|=1u<<unsigned(block.mate);orientations|=1u<<unsigned(hit.orientation);
      require(block.genome_start.value==200 || block.genome_start.value==400,"SJ projected coordinate wrong");require(block.length==16,"SJ projected length wrong");}}
    return true;}));}
  return out.str();};
 require(snapshot(actual,true)==snapshot(expected,false),"SE/PE SJ full occurrence delivery differs");
 okay(forward->find(input,*c,forward_actual));require(snapshot(forward_actual,false)==snapshot(expected,false),"forward full SJ delivery differs");
 // PE preparation reverse-complements mate 2 before creating the combined
 // search read. q/RC(q) therefore has one common orientation; q/q supplies the
 // other orientation while keeping both true mate IDs and nonzero split starts.
 auto alternate=preparePairedFastq("@sj2/1","NN"+q,std::string(34,'I'),"@sj2/2",q+"NN",std::string(34,'I'),2).mapping.view();
 okay(modern->find(alternate,*a,actual));okay(legacy->find(alternate,*b,expected));
 require(snapshot(actual,true)==snapshot(expected,false),"opposite-orientation SJ delivery differs");
 okay(forward->find(alternate,*c,forward_actual));require(snapshot(forward_actual,false)==snapshot(expected,false),"forward opposite-orientation SJ delivery differs");
 require(junctionBlocks>=8 && mates==3 && orientations==3,"SJ delivery missed mate/orientation blocks="+std::to_string(junctionBlocks)+" mates="+std::to_string(mates)+" orientations="+std::to_string(orientations));
 std::cout<<"actual SJ delivery blocks="<<junctionBlocks<<" mates="<<mates<<" orientations="<<orientations<<'\n';
}
void jumpWide(const Fixture& f) {
 auto config=defaultStarSeedConfig();KrinonFmdSeedSearch jump(f.index,f.reference,f.fmd,config,f.keys);
 const auto k=f.fmd->config().kmer_bases,wide=k+8;detail::FmdSearchStatistics stats;detail::fmdSearchStatistics=&stats;
 unsigned queries=0;
 for(unsigned at=0;at<500;at+=7)for(unsigned length:{k,wide-1,wide,wide+1,wide+15}) {
  std::vector<BaseCode> q;for(unsigned i=0;i<length;++i)q.push_back(static_cast<BaseCode>(f.physical[at+i]));
  for(unsigned mutate=0;mutate<2;++mutate){if(mutate)q[std::min<unsigned>(length-1,k+2)]=BaseCode::T;
   auto want=bruteLongest(f,q);std::vector<SuffixSeedPrefix> prefixes(length);
   require(KrinonFmdSearchTestAccess::query(jump,q,prefixes,1)==want,"wide boundary longest differs");KrinonFmdSearchTestAccess::prepare(jump,q,1,prefixes);
   for(unsigned j=0;j<length;++j){const auto requested=length-j;const auto w=bruteLongest(f,std::span(q).first(requested));const auto p=prefixes[j];
    if(w[0]!=requested)require(p.length==0 && p.begin==0 && p.end==0,"wide absent prefix differs");
    else require(p.length==requested && p.begin==w[1] && p.end==w[2],"wide all prefix domain differs");}
   std::array<SuffixSeedPrefix,3> repeat;
   require(KrinonFmdSearchTestAccess::query(jump,q,repeat,0)==want,"jump stride0 longest differs");KrinonFmdSearchTestAccess::prepare(jump,q,0,repeat);
   for(auto p:repeat)require(p.length==(want[0]==length?length:0) && (p.length==0 || (p.begin==want[1] && p.end==want[2])),"jump repeated requested differs");
   ++queries;
  }
 }
 detail::fmdSearchStatistics=nullptr;
 require(stats.jump.attempts && stats.jump.successes && stats.jump.fallbacks && stats.jump.lazy_reverse && !stats.lcp_checks,"jump branches not covered");
 std::cout<<"jump wide/all-prefix/stride0 queries="<<queries<<" fallback="<<stats.jump.fallbacks<<" lazyRC="<<stats.jump.lazy_reverse<<'\n';
}
void jumpLaziness(const Fixture& f) {
 auto config=defaultStarSeedConfig();KrinonFmdSeedSearch jump(f.index,f.reference,f.fmd,config,f.keys);
 const auto k=f.fmd->config().kmer_bases,wide=k+8;unsigned checks=0;
 for(unsigned at=0;at+wide+1<f.physical.size();at+=5){
  std::vector<BaseCode> q;bool canonical=true;std::uint64_t code=0;
  for(unsigned i=0;i<wide+1;++i){canonical&=f.physical[at+i]<4;q.push_back(static_cast<BaseCode>(f.physical[at+i]));if(i<k)code=(code<<2)|f.physical[at+i];}
  if(!canonical)continue;
  for(auto length:{wide,wide+1}){const auto view=std::span(q).first(length);const auto want=bruteLongest(f,view);detail::FmdSearchStatistics st;
   detail::fmdSearchStatistics=&st;const auto actual=KrinonFmdSearchTestAccess::query(jump,view);detail::fmdSearchStatistics=nullptr;
   require(actual==want,"lazy RC exact query differs");const auto entry=f.fmd->entry(code);
   const auto w=bruteLongest(f,std::span(q).first(wide));const bool needs_reverse=entry.count>1 && w[2]-w[1]>1 && length>wide;
   require(st.jump.lazy_reverse==unsigned(needs_reverse),"RCwide eagerly computed or omitted");
   if(entry.count==1)require(st.jump.attempts==0 && st.jump.forward_singletons==1,"singleton k looked up wide/RC");
   if(entry.count>1 && w[2]-w[1]==1)require(st.jump.wide_singletons==1 && st.jump.key_probes[1]==0,"singleton wide read reverse keys");
   ++checks;
  }
 }
 // ACGT repeats centered at 720 form an even-length canonical RC palindrome.
 if(f.reference->storage().forward.size()>740 && wide%2==0 && f.physical[700]==0 && f.physical[701]==1){
  std::vector<BaseCode> q;for(unsigned i=0;i<wide;++i)q.push_back(static_cast<BaseCode>(f.physical[720-wide/2+i]));
  for(unsigned i=0;i<wide;++i)require(unsigned(q[i])==(unsigned(q[wide-1-i])^3),"palindrome fixture wrong");
  require(KrinonFmdSearchTestAccess::query(jump,q)==bruteLongest(f,q),"RC palindrome differs");
 }
 require(checks>0,"lazy RC fixture empty");std::cout<<"lazy-RC/forward-singleton/query-end exact checks="<<checks<<'\n';
}
void forwardScheduling(const std::filesystem::path& directory,unsigned k) {
 const unsigned wide=k+8;
 for(unsigned n:{1u,2u,64u,65u}){
  std::string sequence(600,'C');for(unsigned i=0;i<n;++i)sequence+=std::string(wide,'A')+"N";
  auto f=build(directory/("n"+std::to_string(n)),k,sequence);auto config=defaultStarSeedConfig();
  KrinonFmdSeedSearch search(f.index,f.reference,f.fmd,config,f.keys);KrinonFmdSearchTestAccess::forward(search);
  std::vector<BaseCode> q(wide,BaseCode::A);q.push_back(BaseCode::C);const auto want=bruteLongest(f,q);require(want[0]==wide && want[2]-want[1]==n,"scheduling fixture wrong wide count");
  detail::FmdSearchStatistics stats;detail::fmdSearchStatistics=&stats;auto result=KrinonFmdSearchTestAccess::query(search,q);detail::fmdSearchStatistics=nullptr;
  require(result==want,"forward n1/2/64/65 output differs");
  require(stats.forward.lazy_reverse==(n>64?1u:0u) && stats.rank_pairs==(n>64?1u:0u),"small domain paid RC/rank or large domain omitted it");
  require(stats.forward.immediate_sa==(n>1 && n<=64?1u:0u),"fixed helper capacity dispatch wrong");
  q.resize(wide);stats={};detail::fmdSearchStatistics=&stats;result=KrinonFmdSearchTestAccess::query(search,q);detail::fmdSearchStatistics=nullptr;
  require(result==bruteLongest(f,q) && !stats.forward.lazy_reverse && !stats.forward.immediate_sa && !stats.rank_pairs,"wide query end paid SA/RC/rank");
  q.push_back(BaseCode::N);stats={};detail::fmdSearchStatistics=&stats;result=KrinonFmdSearchTestAccess::query(search,q);detail::fmdSearchStatistics=nullptr;
  require(result==bruteLongest(f,q) && !stats.forward.lazy_reverse && !stats.forward.immediate_sa && !stats.rank_pairs,"noncanonical continuation paid SA/RC/rank");
  for(auto next:{BaseCode::C,BaseCode::T}){
   q.assign(k,BaseCode::A);q.insert(q.end(),9,next);std::vector<SuffixSeedPrefix> prefixes(q.size());stats={};detail::fmdSearchStatistics=&stats;
   result=KrinonFmdSearchTestAccess::query(search,q,prefixes,1);detail::fmdSearchStatistics=nullptr;
   require(result==bruteLongest(f,q) && result[0]==k && result[2]-result[1]==9*n,"absent/collision lost full k domain");
   if(next==BaseCode::C)require(stats.forward.raw_absent_terminations==1 && !stats.forward.collision_empty_fallbacks && !stats.rank_pairs && stats.forward.neighbor_sa_probes<=2,"raw absent did not terminate before FM");
   else require(stats.forward.collision_empty_fallbacks==1 && !stats.forward.raw_absent_terminations,"filtered-empty key did not use retained hybrid fallback");
   KrinonFmdSearchTestAccess::prepare(search,q,1,prefixes);
   for(unsigned i=0;i<prefixes.size();++i){const auto r=q.size()-i;auto w=bruteLongest(f,std::span(q).first(r));const auto p=prefixes[i];
    require(w[0]==r ? p.length==r && p.begin==w[1] && p.end==w[2] : !p.length && !p.begin && !p.end,"forward scheduling prefix oracle differs");}
  }
 }
 std::cout<<"forward dispatch n1/2/64/65, no-RC small domains, rawabsent vs filtered-empty and global prefixes passed\n";
}
void keysFormat(const Fixture& f) {
 const auto k=f.fmd->config().kmer_bases;require(f.keys->size()==f.index->suffixArray().size(),"keys count differs");
 const auto data=f.keys->bytes();
 for(std::uint64_t rank=0;rank<f.keys->size();++rank){const auto pos=f.index->suffixArray()[rank];unsigned value=0;bool stop=false;
  for(unsigned i=0;i<8;++i){stop=stop || pos+k+i>=f.physical.size() || f.physical[pos+k+i]>=4;value=value*4+(stop?3:f.physical[pos+k+i]);}
  // Tail converter defines keys only inside complete k buckets. Check those ranks.
  bool canonical=pos+k<=f.physical.size();for(unsigned i=0;canonical && i<k;++i)canonical=f.physical[pos+i]<4;
  if(canonical)require((unsigned(data[rank*2])|(unsigned(data[rank*2+1])<<8))==value,"loaded key bytes differ from independent reference encoding");
 }
 auto path=f.directory/krinon_tail_extension_file;
 require((std::filesystem::file_size(path)-f.keys->size()*2)%4096!=0,"non-page-aligned keys offset not covered");std::ifstream in(path,std::ios::binary);std::string bytes(std::istreambuf_iterator<char>(in),{});
 auto reject=[&](std::string b){auto corrupt=f.directory/"jump-corrupt.ext";{std::ofstream o(corrupt,std::ios::binary);o.write(b.data(),b.size());}
  require(std::holds_alternative<Failure>(KrinonFmdJumpKeys::load(corrupt,f.index,f.reference,k)),"bad keys artifact accepted");};
 reject(bytes.substr(0,17));reject(bytes.substr(0,bytes.size()-1));auto b=bytes;b.back()^=1;reject(b);
 b=bytes;b[100]^=1;reject(b);b=bytes;b[12]=0;reject(b);
 std::size_t payload=24;for(unsigned i=0;i<4;++i){unsigned n=0;for(unsigned j=0;j<4;++j)n|=unsigned(static_cast<unsigned char>(bytes[payload+j]))<<(8*j);payload+=4+n;}
 b=bytes;b[payload+12]=char(255);reject(b); // oversized directory words
 b=bytes;b[payload+20]^=1;reject(b); // streamed directory checksum corruption
 require(std::holds_alternative<Failure>(KrinonFmdJumpKeys::load(path,f.index,f.reference,k+1)),"wrong k accepted");
 auto changed=f.directory/"jump-changed.ext";std::filesystem::copy_file(path,changed,std::filesystem::copy_options::overwrite_existing);
 auto result=KrinonFmdJumpKeys::load(changed,f.index,f.reference,k,[&]{std::filesystem::rename(changed,f.directory/"jump-original.ext");std::filesystem::copy_file(path,changed);});
 require(std::holds_alternative<Failure>(result),"replaced path published keys lease");
 std::cout<<"keys-only load verified all defined keys, corrupt/truncated/identity/k/path replacement and empty format\n";
}
void format(const Fixture& f) {
 KrinonFmdExtensionBackend builder;std::ifstream in(f.directory/krinon_fmd_extension_file,std::ios::binary);std::string bytes(std::istreambuf_iterator<char>(in),{});
 auto reject=[&](const std::string& data){auto path=f.directory/"corrupt.ext";{std::ofstream out(path,std::ios::binary);out.write(data.data(),data.size());}
  require(std::holds_alternative<Failure>(builder.load({"",path,{}},f.index,f.reference)),"corrupt FMD accepted");};
 reject(bytes.substr(0,17));reject(bytes.substr(0,bytes.size()-1));
 auto mutated=bytes;mutated.back()^=1;reject(mutated);
 mutated=bytes;for(unsigned i=24;i<32;++i)mutated[i]=char(255);reject(mutated);
 mutated=bytes;mutated[100]^=1;reject(mutated); // bound core identity
 mutated=bytes;mutated[12]=31;reject(mutated);
 unsigned checks=0;const auto changed=f.directory/"changed.ext";
 auto status=builder.convert(f.directory/krinon_search_extension_file,changed,f.index,f.reference,2,[&]{if(++checks==2)throw std::runtime_error("injected changed input");});
 require(std::holds_alternative<Failure>(status) && checks==2 && !std::filesystem::exists(changed) && std::filesystem::exists(changed.string()+".writing"),"changed input published");
 auto blocked=f.directory/"blocked.ext";{std::ofstream out(blocked.string()+".writing");out<<"owned by someone else";}
 require(std::holds_alternative<Failure>(builder.convert(f.directory/krinon_search_extension_file,blocked,f.index,f.reference,1)),"exclusive writing collision accepted");
}

}
int main(int argc,char** argv){try{
 const unsigned k=argc>1?std::stoul(argv[1]):3;
 auto dir=std::filesystem::temp_directory_path()/("krinon-fmd-"+std::to_string(::getpid())+"-"+std::to_string(k));
 std::mt19937 rng(12591);std::string sequence(1000,'A');for(auto& c:sequence)c="ACGT"[rng()%4];
 sequence.replace(20,80,std::string(80,'A'));sequence.replace(150,16,"ACGTNNACGTNNACGT");sequence.replace(500,120,sequence.substr(200,120));
 std::string palindrome;for(unsigned i=0;i<10;++i)palindrome+="ACGT";sequence.replace(700,40,palindrome);
 auto mixed=build(dir/"mixed",k,sequence);verify(mixed,6);direct(mixed);reads(mixed);junctionDelivery(mixed);jumpWide(mixed);jumpLaziness(mixed);keysFormat(mixed);format(mixed);
 auto repeated=build(dir/"repeated",k,std::string(700,'A'));verify(repeated,5);direct(repeated);reads(repeated);junctionDelivery(repeated);jumpWide(repeated);jumpLaziness(repeated);keysFormat(repeated);
 forwardScheduling(dir/"forward-scheduling",k);
 auto empty=build(dir/"empty",k,"NNNN");verify(empty,4);keysFormat(empty);
 FmdBlock block{};for(unsigned a=0;a<4;++a){block.checkpoint[a]=(1ULL<<33)+a;block.plane[a]=~0ULL;}
 auto high=detail::fmdRankPortable(&block,0,63);for(unsigned a=0;a<4;++a)require(high.lower[a]==(1ULL<<33)+a && high.upper[a]==(1ULL<<33)+a+63,"64-bit checkpoint truncated");
 std::cout<<"FMD oracle passed k="<<k<<"\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
