#include "../../pipeline/single_end/interleaved_pipeline.hpp"
// Reuse the established complete snapshots, independent SA oracle and named risk fixtures.
#define main original_anchor_pair_test_main
#include "anchor_pair.cpp"
#undef main
#include "../../pipeline/single_end/splice_pair.hpp"
namespace {
std::string effectsText(const FragmentEffects& e){
 std::ostringstream s;s<<samText(checked(encodeSam(e.fragment,e.output)).sam);
 s<<"J"<<e.junctions.fragment.file_group<<','<<e.junctions.fragment.ordinal;for(const auto& j:e.junctions.ordered)s<<';'<<j.key.start.value<<','<<j.key.gap<<','<<int(j.strand)<<','<<int(j.motif)<<','<<int(j.annotation)<<','<<j.overhang<<','<<j.unique_fragment;
 const auto& x=e.statistics;s<<"T"<<x.reads<<','<<x.read_bases<<','<<x.mapped_unique<<','<<x.mapped_multiple<<','<<x.mapped_bases<<','<<x.mismatches<<','<<x.insertion_count<<','<<x.deletion_count<<','<<x.insertion_bases<<','<<x.deletion_bases<<','<<x.mapped_portion<<','<<x.annotated_splices<<','<<x.unmapped_other<<','<<x.unmapped_short<<','<<x.unmapped_mismatch<<','<<x.unmapped_multi<<','<<x.unmapped_all;for(auto v:x.splices_by_motif)s<<','<<v;
 s<<"D"<<e.output.disposition.mate_mapped[0]<<e.output.disposition.mate_mapped[1]<<','<<e.output.disposition.legacy_unmap_type_after_output<<','<<e.output.disposition.count_as_unmapped_all;for(const auto& u:e.output.unmapped)s<<"U"<<int(u.mate)<<':'<<u.encoded_record;for(const auto& q:e.quality.by_mate){s<<"Q";for(const auto& v:q)s<<int(v.value)<<','<<v.count<<';';}return s.str();
}
struct TwoSearch:ISuffixSeedSearch {
 SplicePairHit h;explicit TwoSearch(SplicePairHit hit):h(hit){}
 Status search(const MappingRead&,SuffixSeedSearchResult& out)const override {
  out={};out.splits.push_back({{{0},{h.length}},MateId::First});
  out.pieces.push_back({0,h.prefix.length,0,1,h.prefix.rank,h.prefix.rank,0});
  out.pieces.push_back({h.length-h.reverse.length,h.reverse.length,1,1,h.reverse.rank,h.reverse.rank,0});
  out.counters={2,2,0,0,0,std::max(h.prefix.length,h.reverse.length),h.length};return std::monostate{};
 }
};
Fixture buildSplicePositive(const std::filesystem::path& dir){
 std::filesystem::create_directories(dir);std::mt19937 rng(2711);std::string text(12000,'A');for(auto& c:text)c="ACGT"[rng()%4];
 // Fixed canonical two-exon locus; prevent either natural anchor extending through the gap.
 text[229]='C';text[400]='A';text.replace(230,2,"GT");text.replace(398,2,"AG");
 const std::array<std::pair<std::string,std::string>,6> motifs{{{"GT","AG"},{"CT","AC"},{"GC","AG"},{"CT","GC"},{"AT","AC"},{"GT","AT"}}};
 for(unsigned i=0;i<6;++i){auto a=1000+i*1000,b=a+200;text.replace(a+30,2,motifs[i].first);text.replace(b-2,2,motifs[i].second);text[a+29]=motifs[i].second.back()=='C'?'A':'C';text[b]=motifs[i].first.front()=='A'?'C':'A';}
 for(auto spec:{std::array<unsigned,4>{8000,14,8200,76},{9000,14,9200,241},{10000,14,10200,242},{7000,13,7200,77}}){auto a=spec[0],n=spec[1],b=spec[2];text[a+n-1]='C';text[b]='A';text.replace(a+n,2,"GT");text.replace(b-2,2,"AG");}
 // One actual overlapping natural anchor: read next G matches the first donor base,
 // then A differs from donor T. Full raw P=31 is retained, never truncated to30.
 text[10530]='G';text[10531]='T';text[10700]='G';text[10701]='A';text[10529]='C';text.replace(10698,2,"AG");
 {std::ofstream fa(dir/"ref.fa");fa<<">chr1\n"<<text<<"\n>chr2\n"<<text.substr(11000,320)<<'\n';}
 GenomeReferenceService service;auto built=checked(service.buildBase({{dir/"ref.fa"},dir,{"krinon-reference-v1",1,{{"genomeChrBinNbits",{},{"8"},"test"}}}}));auto ref=std::static_pointer_cast<const GenomeReferenceData>(built.lease);
 SjdbEntry j{};j.id={0};j.lookup_intron=j.reported_intron={{230},{400}};j.donor_sequence_begin={214};j.acceptor_sequence_begin={400};j.strand=Strand::Plus;j.motif=Motif::GT_AG;std::vector<SjdbEntry> js{j};ref=std::make_shared<GenomeReferenceData>(ref->storageLease(),js,makeSyntheticJunctionSequence(js,ref->storage().forward,16),16);
 SuffixArrayIndexBackend backend;auto idx=std::static_pointer_cast<const SuffixArrayIndex>(checked(backend.build({"krinon-sa",dir/"index.sa",{"krinon-sa-v3",3,{{"genomeSAindexNbases",{},{"4"},"test"}}}},ref)));KrinonExtensionBackend extension({4,16});auto ext=std::static_pointer_cast<const KrinonSearchExtension>(checked(extension.build({},idx,ref)));auto physical=makeStarPhysicalSequence(*ref,0);return {ref,idx,ext,{physical.begin(),physical.end()},text,{}};
}
void initialSpliceOracle(const Fixture& f){
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::BackendNative,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<KrinonSeedSearch>(f.index,f.ref,f.ext,plan->compatibility_policy),"krinon-seed-v1");
 auto window=checked(makeKrinonWindowBuilder(f.ref));auto stitch=checked(makeKrinonSingleStitcher(f.ref));const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);
 SingleCandidateMappingConfig c{{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0},defaultStarSingleStitchConfig(),defaultStarScoreConfig(),{650,1024,20,10000,255}};
 auto mapper=std::dynamic_pointer_cast<const SplicePairMapper>(checked(makeSplicePairMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),true)));require(mapper&&mapper->backendId()=="splice-pair-se-v1","actual splice binding");
 auto old=checked(makeAnchorPairMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),true));auto mw=checked(mapper->createWorkspace({UINT64_MAX,128})),ow=checked(old->createWorkspace({UINT64_MAX,128}));unsigned accepted=0;
 const std::vector<std::array<unsigned,4>> cases{{200,30,400,30},{1000,30,1200,30},{2000,30,2200,30},{3000,30,3200,30},{4000,30,4200,30},{5000,30,5200,30},{6000,30,6200,30},{8000,14,8200,76},{9000,14,9200,241},{10500,30,10700,30}};
 for(const auto spec:cases){const std::string joined=f.text.substr(spec[0],spec[1])+f.text.substr(spec[2],spec[3]);
 for(bool reverse:{false,true}){
  const auto q=reverse?rc(joined):joined;auto read=prepareSingleFastq("@splice",q,std::string(q.size(),'I'),100+reverse);
  CandidateSet baseline,alternate,normal,expected;SplicePairAudit audit;okay(mapper->mapShadow(read.mapping,*mw,baseline,alternate,audit));okay(old->mapSingle(read.mapping,*ow,expected));
  require(candidateSnapshot(baseline)==candidateSnapshot(expected),"shadow baseline exactly21 including old priority");
  std::cout<<"SPLICE initial direction="<<reverse<<" P="<<audit.probe.old.prefix<<" Q="<<audit.probe.reverse_length<<" reason="<<splicePairReasonName(audit.probe.reason)<<" attempted="<<audit.probe.attempted<<" accepted="<<audit.probe.accepted<<'\n';
  require(audit.probe.attempted&&audit.probe.hit.has_value(),"initial natural two-exon attempt");const auto& h=*audit.probe.hit;
  auto pr=brute(f,std::span(read.mapping.view().encoded[0]).first(h.prefix.length)),qr=brute(f,std::span(read.mapping.view().encoded[2]).first(h.reverse.length));require(pr.size()==1&&qr.size()==1&&pr[0]==h.prefix.rank&&qr[0]==h.reverse.rank,"independent complete raw singleton intervals");
  require(brute(f,std::span(read.mapping.view().encoded[0]).first(h.prefix.length+1)).empty()&&brute(f,std::span(read.mapping.view().encoded[2]).first(h.reverse.length+1)).empty(),"raw longest no truncation");
  auto two=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<TwoSearch>(h),"two-real-seeds-oracle");auto sw=checked(two->createWorkspace(c.limits,{UINT64_MAX,128}));SeedBatch seeds;okay(two->find(read.mapping.view(),*sw,seeds));auto ww=checked(window->createWorkspace(c.window,f.ref->view(),c.limits,{UINT64_MAX,128}));WindowBatch oracle,direct;okay(window->build(read.mapping.view(),seeds,f.ref->view(),c.window,*ww,oracle));okay(makeSplicePairWindow(h,*f.ref,c.window,direct));
  require(windowSnapshot(oracle)==windowSnapshot(direct),"two real native seeds vs direct window all fields");
  auto tw=checked(stitch->createWorkspace(c.stitch,c.score,f.ref->view(),c.limits,{UINT64_MAX,128}));CandidateSet candidates;okay(stitch->stitchSingle(read.mapping,oracle,f.ref->view(),c.stitch,c.score,*tw,candidates));std::cout<<"TWO_SEED_ORACLE "<<candidateSnapshot(candidates)<<'\n';
  require(splicePairPostcondition(h,read.mapping.view(),candidates),"natural canonical two-block full postcondition");
  for(unsigned fault=0;fault<8;++fault){auto bad=candidates;auto& x=bad.candidates[0];switch(fault){case 0:x.blocks.push_back(x.blocks.back());break;case 1:x.blocks[0].length=13;break;case 2:x.boundaries[0].motif=Motif::Noncanonical;break;case 3:x.metrics.mismatches=1;break;case 4:x.read_start={1};break;case 5:bad.candidates.push_back(x);break;case 6:bad.markers.normal_early_stop=true;break;case 7:bad.best.reset();break;}require(!splicePairPostcondition(h,read.mapping.view(),bad),"artificial shape/secondary/clip/microexon postcondition rejection");}
require(audit.probe.accepted,"natural positive splice accepted");++accepted;
  require(candidateSnapshot(expected)==candidateSnapshot(alternate),"simple natural fixture complete21 candidates equivalent");
  require(candidateSnapshot(candidates)==candidateSnapshot(alternate),"alternate is unmodified complete old stitch output");okay(mapper->mapSingle(read.mapping,*mw,normal));require(candidateSnapshot(normal)==candidateSnapshot(alternate),"normal equals shadow strategy");
  LegacyRandomState x{std::mt19937(7),{}},y=x;require(sam(read,normal,f,c.stitch,x)==sam(read,alternate,f,c.stitch,y)&&x.engine==y.engine,"complete strategy SAM/RNG");require(audit.probe.old.pair.initial_queries[1]==1,"reverse initial query once");require(audit.timing_valid&&audit.probe.timing_valid,"nested timing subtraction valid");
 }
 }
 require(accepted==2*cases.size(),"both strand splice positive matrix");std::cout<<"initial splice full oracle passed\n";
}
void projectionBoundaries(const Fixture& f){
 const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);WindowConfig w{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};auto c=defaultStarSingleStitchConfig().common;
 const auto end=2*f.ref->storage().forward.size()+20;
 auto run=[&](unsigned L,unsigned P,unsigned Q,std::uint64_t I,bool rev,WindowConfig wc,StitchCommonConfig sc){const std::uint64_t left=100,right=left+L-(rev?P:Q)+I;const auto p=rev?end-P-right:left,q=rev?left:end-Q-right;SplicePairHit h;return projectSplicePair(*f.ref,p,P,q,Q,L,wc,sc,h);};
 for(bool rev:{false,true}){
  // Reverse physical inputs swap actual exon sizes, preserving their read-space coverage.
  for(auto spec:{std::array<unsigned,3>{28,14,14},{90,14,76},{90,30,61},{255,14,241}})require(run(spec[0],spec[1],spec[2],170,rev,w,c)==SplicePairReason::Accepted,"projection P14/short-half/overlap/L255");
  require(run(90,13,77,170,rev,w,c)==SplicePairReason::Short&&run(90,77,13,170,rev,w,c)==SplicePairReason::Short,"P/Q13 rejection");
  require(run(90,30,59,170,rev,w,c)==SplicePairReason::Coverage,"unanchored middle one-base rejection");
  require(run(256,14,242,170,rev,w,c)==SplicePairReason::Short,"L256 guard");
 }
 require(run(60,30,30,0,false,w,c)==SplicePairReason::Geometry,"continuous locus not splice");
 require(run(60,30,30,20,false,w,c)==SplicePairReason::Geometry&&run(60,30,30,21,false,w,c)==SplicePairReason::Accepted,"intronMin exact boundary");
 c.alignIntronMax=170;require(run(60,30,30,170,false,w,c)==SplicePairReason::Accepted&&run(60,30,30,171,false,w,c)==SplicePairReason::Geometry,"nonzero Max inclusive");c.alignIntronMax=0;
 require(run(60,30,30,3000,false,w,c)==SplicePairReason::Window,"Max0 retains window distance bound");
 SplicePairHit h;const auto R=f.ref->storage().forward.size();for(auto p:{R,R+19,2*R+20,2*R+40,UINT64_MAX})require(projectSplicePair(*f.ref,p,30,end-30-300,30,60,w,c,h)!=SplicePairReason::Accepted,"padding/synthetic/overflow rejected");
 require(projectSplicePair(*f.ref,100,30,300,30,60,w,c,h)==SplicePairReason::Direction,"same physical orientation rejected");
 const auto chr2=f.ref->storage().metadata.chromosomes[1].start.value;require(projectSplicePair(*f.ref,100,30,end-30-chr2,30,60,w,c,h)==SplicePairReason::Direction,"cross chromosome rejected");
 std::cout<<"projection boundary matrix passed\n";
}
struct SpliceCheck {unsigned calls=0;unsigned action=0;};
Result<AnchorUniqueDecision> spliceDecline(void* p,const SplicePairHit&){auto& c=*static_cast<SpliceCheck*>(p);++c.calls;if(c.action==1)return Failure{ErrorKind::Input,Stage::Stitch,{},1,"injected splice failure"};if(c.action==2)throw std::runtime_error("injected splice exception");return AnchorUniqueDecision::Decline;}
Result<AnchorUniqueDecision> oldDecline(void*,const AnchorUniqueHit&){return AnchorUniqueDecision::Decline;}
void continuationOracle(const Fixture& f,const Fixture& risk){
 const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);WindowConfig wc{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};
 unsigned prefix=0,ordinary=0,unused=0,attempt=0;
 std::vector<std::string> reads{f.text.substr(200,30)+f.text.substr(400,30),f.text.substr(8000,14)+f.text.substr(8200,76),f.text.substr(7000,13)+f.text.substr(7200,77),f.text.substr(10000,14)+f.text.substr(10200,242),f.text.substr(700,90),mutate(f.text.substr(700,90),{60}),mutate(f.text.substr(11000,90),{60}),std::string(90,'N'),""};
 auto gap=reads[0];gap[30]='C';reads.push_back(gap);const auto n=reads.size();for(unsigned i=0;i<n;++i)reads.push_back(rc(reads[i]));
 for(auto capacity:{0u,1000u}){
  auto config=defaultStarSeedConfig();config.seedPerReadNmax=capacity;KrinonSeedSearch search(f.index,f.ref,f.ext,config);
  SplicePairProbe probe;probe.limits=splicePairLimits(wc,defaultStarSingleStitchConfig().common);probe.old.callback=oldDecline;probe.old.stop_on_accept=true;probe.old.profile=true;probe.callback=spliceDecline;SpliceCheck check;probe.context=&check;
  for(unsigned i=0;i<reads.size();++i){auto read=prepareSingleFastq("@continue",reads[i],std::string(reads[i].size(),'I'),i);SuffixSeedSearchResult expected,actual;AnchorUniqueProbe old;old.callback=oldDecline;old.stop_on_accept=true;auto a=search.searchAnchorPair(read.mapping.view(),expected,old),b=search.searchSplicePair(read.mapping.view(),actual,probe);
   require(statusText(a)==statusText(b)&&seedSnapshot(expected)==seedSnapshot(actual),"splice decline exact native pieces/prefix/counters/store order/Capacity");require(probe.old.pair.initial_queries[0]<=1&&probe.old.pair.initial_queries[1]<=1,"all natural initial queries once");require(probe.timing_valid,"seed timing no negative clamp");if(i==6){require(probe.old.reason==AnchorUniqueReason::Multiple&&probe.reason==SplicePairReason::Multiple&&probe.old.raw_end-probe.old.raw_begin>=2&&!probe.attempted,"raw complete partial multiplicity not truncated to singleton");}
   if(probe.extra_reverse){require(probe.reused!=probe.unused,"new reverse reused/unused exhaustive");prefix+=probe.consumed_by==1;ordinary+=probe.consumed_by==2;unused+=probe.unused;}attempt+=probe.attempted;
  }
 }
 // The original21 named risk remains a whole priority case for its first60 bases.
 {KrinonSeedSearch search(risk.index,risk.ref,risk.ext,defaultStarSeedConfig());auto q=risk.text.substr(200,30)+risk.text.substr(400,30);auto read=prepareSingleFastq("@oldwhole",q,std::string(q.size(),'I'),900);SplicePairProbe probe;probe.limits=splicePairLimits(wc,defaultStarSingleStitchConfig().common);probe.old.callback=oldDecline;probe.old.stop_on_accept=true;probe.callback=spliceDecline;SpliceCheck check;probe.context=&check;SuffixSeedSearchResult out;okay(search.searchSplicePair(read.mapping.view(),out,probe));require(probe.old.whole.hit&&!probe.attempted&&!check.calls,"original risk continuous60 is17 priority");}
 // Same native search object/probe is reused after true Failure and an exception.
 KrinonSeedSearch search(f.index,f.ref,f.ext,defaultStarSeedConfig());auto read=prepareSingleFastq("@failure",reads[0],std::string(reads[0].size(),'I'),991);SplicePairProbe probe;probe.limits=splicePairLimits(wc,defaultStarSingleStitchConfig().common);probe.old.callback=oldDecline;probe.old.stop_on_accept=true;probe.callback=spliceDecline;SpliceCheck check;probe.context=&check;SuffixSeedSearchResult out;
 check.action=1;auto failed=search.searchSplicePair(read.mapping.view(),out,probe);const auto* failure=std::get_if<Failure>(&failed);require(failure&&failure->fragment&&failure->fragment->ordinal==991&&failure->message=="injected splice failure","callback Failure original identity");
 check.action=2;bool threw=false;try{search.searchSplicePair(read.mapping.view(),out,probe);}catch(const std::runtime_error& e){threw=std::string(e.what())=="injected splice exception";}require(threw,"callback exception preserved");check.action=0;okay(search.searchSplicePair(read.mapping.view(),out,probe));require(probe.attempted&&!probe.accepted,"same object recovery after Failure/exception");
 std::cout<<"continuation attempts="<<attempt<<" prefix="<<prefix<<" ordinary="<<ordinary<<" unused="<<unused<<'\n';require(attempt&&prefix&&ordinary&&unused,"both natural reverse consumers and unused Capacity covered");
}

void riskAndPipelineOracle(const Fixture& f,const std::string& label){
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::BackendNative,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});
 auto finder=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<KrinonSeedSearch>(f.index,f.ref,f.ext,plan->compatibility_policy),"krinon-seed-v1");auto window=checked(makeKrinonWindowBuilder(f.ref));auto stitch=checked(makeKrinonSingleStitcher(f.ref));const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);
 SingleCandidateMappingConfig c{{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0},defaultStarSingleStitchConfig(),defaultStarScoreConfig(),{650,1024,20,10000,255}};
 auto mapper=std::dynamic_pointer_cast<const SplicePairMapper>(checked(makeSplicePairMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),true)));auto old=checked(makeAnchorPairMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),true));auto mw=checked(mapper->createWorkspace({UINT64_MAX,128})),ow=checked(old->createWorkspace({UINT64_MAX,128}));
 const SinglePipelineConfig pc{defaultStarSelectionConfig(),defaultStarReadFilterConfig(),defaultStarSjOutputConfig(),defaultStarSamConfig(),c.stitch,c.limits};auto selector=makeStarAlignmentSelector();auto projector=makeStarSingleSamProjector();auto pipeline=checked(composeSinglePipeline(f.ref,{mapper,selector,projector},pc));auto pw=checked(pipeline->createWorkspace({UINT64_MAX,128}));auto sw=checked(projector->createWorkspace(pc.sam,c.limits,{UINT64_MAX,128}));
 std::vector<std::string> queries{f.negative,rc(f.negative)};if(label=="named-natural")queries.insert(queries.end(),{f.text.substr(700,90),mutate(f.text.substr(700,90),{60}),mutate(f.text.substr(700,90),{89}),mutate(f.text.substr(700,90),{60,70,80}),f.text.substr(3890,90),std::string(90,'N')});
 unsigned changed=0,old_pair=0,old_whole=0;
 for(unsigned i=0;i<queries.size();++i){const auto& q=queries[i];auto read=prepareSingleFastq("@risk"+std::to_string(i),q,std::string(q.size(),'I'),i);CandidateSet expected,baseline,alternate,normal;SplicePairAudit audit;okay(old->mapSingle(read.mapping,*ow,expected));okay(mapper->mapShadow(read.mapping,*mw,baseline,alternate,audit));require(candidateSnapshot(expected)==candidateSnapshot(baseline),"risk shadow baseline exactly21 all candidate fields");okay(mapper->mapSingle(read.mapping,*mw,normal));require(candidateSnapshot(normal)==candidateSnapshot(audit.probe.accepted?alternate:baseline),"risk normal equals audited strategy");if(label=="isolated-secondary"&&i==0)require(audit.probe.reverse_length==79&&audit.probe.reverse_end-audit.probe.reverse_begin==1&&audit.probe.reason==SplicePairReason::Direction,"longer natural reverse elsewhere retained intact and rejected");old_pair+=audit.probe.old.accepted;old_whole+=bool(audit.probe.old.whole.hit);require(!((audit.probe.old.accepted||audit.probe.old.whole.hit)&&audit.probe.attempted),"17/21 accept wins before splice callback");
  if(audit.probe.accepted){const auto& h=*audit.probe.hit;auto two=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<TwoSearch>(h),"risk-two-real-seeds");auto seedw=checked(two->createWorkspace(c.limits,{UINT64_MAX,128}));SeedBatch seeds;okay(two->find(read.mapping.view(),*seedw,seeds));auto ww=checked(window->createWorkspace(c.window,f.ref->view(),c.limits,{UINT64_MAX,128}));WindowBatch b,d;okay(window->build(read.mapping.view(),seeds,f.ref->view(),c.window,*ww,b));okay(makeSplicePairWindow(h,*f.ref,c.window,d));require(windowSnapshot(b)==windowSnapshot(d),"risk two seed old builder invariant");auto tw=checked(stitch->createWorkspace(c.stitch,c.score,f.ref->view(),c.limits,{UINT64_MAX,128}));CandidateSet original;okay(stitch->stitchSingle(read.mapping,b,f.ref->view(),c.stitch,c.score,*tw,original));require(candidateSnapshot(original)==candidateSnapshot(alternate),"risk original stitch all fields never weakened");}
  LegacyRandomState rng{std::mt19937(19),{}},other=rng;SelectionResult selected;okay(selector->select(read.mapping.view(),normal,pc.select,other,selected));auto filtered=checked(filterRead(read.mapping.view(),normal,selected,pc.filter));auto effects=checked(finalizeSingle(read,normal,selected,filtered,f.ref->view(),pc,*projector,*sw));auto done=checked(pipeline->traceSingle(prepareSingleFastq("@risk"+std::to_string(i),q,std::string(q.size(),'I'),i),*pw,rng));require(effectsText(effects)==effectsText(done.effects)&&candidateSnapshot(normal)==candidateSnapshot(done.candidates)&&rng.engine==other.engine&&rng.uniform_0_1.param()==other.uniform_0_1.param(),"risk complete SAM/SJ/Stats/Quality/disposition and RNG");
  const auto oldsam=samText(sam(read,baseline,f,c.stitch,other)),newsam=samText(sam(read,normal,f,c.stitch,rng));if(candidateSnapshot(baseline)!=candidateSnapshot(normal)||oldsam!=newsam){++changed;std::cout<<"RISK_D "<<label<<" read="<<i<<" P="<<audit.probe.old.prefix<<" Q="<<audit.probe.reverse_length<<" reason="<<splicePairReasonName(audit.probe.reason)<<"\nOLD "<<candidateSnapshot(baseline)<<"\nNEW "<<candidateSnapshot(normal)<<"\nOLD_SAM\n"<<oldsam<<"NEW_SAM\n"<<newsam;}
  require(!audit.probe.context&&!audit.probe.callback&&!audit.probe.old.context&&!audit.probe.old.callback,"all callback borrows cleared");
 }
 if(label=="named-natural")require(old_pair&&old_whole,"real old17/21 priority positive matrix");
 std::cout<<"risk fixture="<<label<<" complete_differences="<<changed<<" old_whole="<<old_whole<<" old_pair="<<old_pair<<'\n';
 // Binding fallback retains the exact original mapper; no fake backend label.
 auto selection=defaultStarSelectionConfig();selection.outMultimapperOrder="Random";
 auto scalar=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<StarSeedSearch>(f.index,f.ref,plan->compatibility_policy),"star-scalar");require(checked(makeSplicePairMapper(f.ref,scalar,window,stitch,c,defaultStarSelectionConfig(),true))->backendId()!="splice-pair-se-v1","nonbyte capability fallback");
 auto off=checked(bindInterleavedSinglePipeline(f.ref,{mapper,selector,projector},pc,pipeline,SeInterleaveMode::Four,false));require(off.get()==pipeline.get(),"splice has no interleaved lanes; explicit off fallback");
 require(checked(makeSplicePairMapper(f.ref,finder,window,stitch,c,selection,true))->backendId()!="splice-pair-se-v1","Random fallback");require(checked(makeSplicePairMapper(f.ref,finder,window,stitch,c,defaultStarSelectionConfig(),false))->backendId()!="splice-pair-se-v1","PE fallback");
 auto nondefault=c;nondefault.window.seedPerWindowNmax=49;require(checked(makeSplicePairMapper(f.ref,finder,window,stitch,nondefault,defaultStarSelectionConfig(),true))->backendId()!="splice-pair-se-v1","window config fallback");
 auto alternateStitch=checked(makeKrinonCompactDirectSingleStitcher(f.ref));require(checked(makeSplicePairMapper(f.ref,finder,window,alternateStitch,c,defaultStarSelectionConfig(),true))->backendId()!="splice-pair-se-v1","nonlegacy stitch fallback");
 for(auto budget:{WorkspaceBudget{UINT64_MAX-1,128},WorkspaceBudget{UINT64_MAX,64}}){auto nw=checked(mapper->createWorkspace(budget)),bw=checked(old->createWorkspace(budget));auto read=prepareSingleFastq("@budget",queries[0],std::string(queries[0].size(),'I'),909);CandidateSet a,b;SplicePairAudit audit;okay(mapper->mapMeasured(read.mapping,*nw,a,audit));okay(old->mapSingle(read.mapping,*bw,b));require(candidateSnapshot(a)==candidateSnapshot(b)&&!audit.probe.attempted&&!audit.probe.old.attempted,"nondefault workspace full original path");}
 if(label=="isolated-secondary"){
  auto a=checked(makeSplicePairMapper(f.ref,finder,window,stitch,c,selection,true)),b=checked(composeSingleCandidateMapper(f.ref,finder,window,stitch,c));auto pa=checked(composeSinglePipeline(f.ref,{a,selector,projector},{selection,pc.filter,pc.sj,pc.sam,pc.stitch,pc.limits})),pb=checked(composeSinglePipeline(f.ref,{b,selector,projector},{selection,pc.filter,pc.sj,pc.sam,pc.stitch,pc.limits}));auto wa=checked(pa->createWorkspace({UINT64_MAX,128})),wb=checked(pb->createWorkspace({UINT64_MAX,128}));LegacyRandomState ra{std::mt19937(7),{}},rb=ra,before=ra;auto make=[&]{return prepareSingleFastq("@random",f.negative,std::string(f.negative.size(),'I'),99);};auto ea=checked(pa->computeSingle(make(),*wa,ra)),eb=checked(pb->computeSingle(make(),*wb,rb));require(effectsText(ea)==effectsText(eb)&&ra.engine==rb.engine&&ra.engine!=before.engine,"Random fallback truly consumes matching RNG with full effects");
 }
}

class SpliceFaultStitch:public ISingleStitcher {
 std::shared_ptr<const ISingleStitcher> delegate_;
public:
 mutable unsigned action=0;explicit SpliceFaultStitch(std::shared_ptr<const ISingleStitcher> d):delegate_(std::move(d)){}
 std::string_view backendId()const noexcept override{return delegate_->backendId();}
 Result<std::unique_ptr<StageWorkspace>> createWorkspace(const SingleStitchConfig& a,const ScoreConfig& b,const ReferenceView& c,const CompatibilityLimits& d,const WorkspaceBudget& e)const override{return delegate_->createWorkspace(a,b,c,d,e);}
 Status stitchSingle(const SingleMappingRead& a,const WindowBatch& b,const ReferenceView& c,const SingleStitchConfig& d,const ScoreConfig& e,StageWorkspace& w,CandidateSet& out)const override{if(action==1)return Failure{ErrorKind::Index,Stage::Stitch,{},1,"splice injected stitch Failure"};if(action==2)throw std::runtime_error("splice injected stitch exception");return delegate_->stitchSingle(a,b,c,d,e,w,out);}
};
void mapperLifetimeOracle(const Fixture& f){
 auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{{SeedContract::Star2711bEquivalent,HitOrder::BackendNative,true,true,true,1,std::string(star_seed_search_domain)},{},defaultStarSeedConfig(),{}});auto finder=makeSuffixSeedFinder(f.index,f.ref,plan,std::make_unique<KrinonSeedSearch>(f.index,f.ref,f.ext,plan->compatibility_policy),"krinon-seed-v1");auto window=checked(makeKrinonWindowBuilder(f.ref));auto fault=std::make_shared<SpliceFaultStitch>(checked(makeKrinonSingleStitcher(f.ref)));const auto bits=std::min(16u,f.ref->storage().chromosome_bin_bits);SingleCandidateMappingConfig c{{50,bits,f.ref->storage().chromosome_bin_bits-bits,(f.ref->storage().forward.size()+f.ref->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0},defaultStarSingleStitchConfig(),defaultStarScoreConfig(),{650,1024,20,10000,255}};auto mapper=std::dynamic_pointer_cast<const SplicePairMapper>(checked(makeSplicePairMapper(f.ref,finder,window,fault,c,defaultStarSelectionConfig(),true)));auto w=checked(mapper->createWorkspace({UINT64_MAX,128}));const auto q=f.text.substr(200,30)+f.text.substr(400,30);auto read=prepareSingleFastq("@life",q,std::string(q.size(),'I'),700);CandidateSet base,alternate,normal;SplicePairAudit audit;okay(mapper->mapShadow(read.mapping,*w,base,alternate,audit));const auto expected=candidateSnapshot(alternate);std::size_t count=0;okay(mapper->visitShadowWindows(*w,read.original.id,&count,countEvidence));require(count>0,"current shadow window lease valid");auto wrong=read.original.id;++wrong.ordinal;require(std::holds_alternative<Failure>(mapper->visitShadowWindows(*w,wrong,&count,countEvidence)),"wrong fragment visitor rejected");
 for(unsigned action:{1u,2u}){fault->action=action;bool threw=false;Status status;try{status=mapper->mapShadow(read.mapping,*w,base,alternate,audit);}catch(const std::runtime_error& e){threw=std::string(e.what())=="splice injected stitch exception";}if(action==1){const auto* f=std::get_if<Failure>(&status);require(f&&f->fragment&&f->fragment->ordinal==700,"mapper callback Failure attributed to read");}else require(threw,"mapper callback original exception preserved");require(!audit.probe.context&&!audit.probe.callback&&!audit.probe.old.context&&!audit.probe.old.callback,"mapper callback cleanup on Failure/exception");require(std::holds_alternative<Failure>(mapper->visitShadowWindows(*w,read.original.id,&count,countEvidence)),"failed shadow cannot expose stale windows");fault->action=0;okay(mapper->mapSingle(read.mapping,*w,normal));require(candidateSnapshot(normal)==expected,"same mapper/workspace complete recovery");require(std::holds_alternative<Failure>(mapper->visitShadowWindows(*w,read.original.id,&count,countEvidence)),"normal invalidates old shadow lease");}
 std::cout<<"mapper callback Failure/exception/current-fragment lease/reuse passed\n";
 const auto basebudget=interleavedObjectBudget();const auto addition=sizeof(SplicePairAudit)+sizeof(SplicePairHit)+2*sizeof(WindowSeed)+16*sizeof(std::uint64_t)+128;require(basebudget.worker()+addition<=2097152&&32*(basebudget.worker()+addition)+basebudget.shared<=67108864,"fixed splice state fits existing controlled64MiB envelope");std::cout<<"splice_storage hit="<<sizeof(SplicePairHit)<<" probe="<<sizeof(SplicePairProbe)<<" audit="<<sizeof(SplicePairAudit)<<" seed="<<sizeof(WindowSeed)<<" scalar_limit="<<sizeof(SplicePairLimits)<<" conservative_add="<<addition<<" worker_envelope="<<basebudget.worker()+addition<<" total32_envelope="<<32*(basebudget.worker()+addition)+basebudget.shared<<'\n';
}
void emitFixture(const std::filesystem::path& directory){
 auto f=buildSplicePositive(directory);checked(saveGenomeReference(*f.ref,directory));KrinonExtensionBackend ext;okay(ext.save(*f.ext,directory/"krinon-search.ext"));
 const auto joined=f.text.substr(200,30)+f.text.substr(400,30);const auto shortanchor=f.text.substr(8000,14)+f.text.substr(8200,76),longread=f.text.substr(9000,14)+f.text.substr(9200,241);auto gap=joined;gap[30]='C';
 const std::vector<std::string> q{f.text.substr(700,90),mutate(f.text.substr(700,90),{60}),joined,rc(joined),shortanchor,longread,gap,std::string(90,'N')};
 std::ofstream reads(directory/"mixed.fastq"),small(directory/"small.fastq"),metadata(directory/"fixed-queries.tsv");require(bool(reads)&&bool(small)&&bool(metadata),"fixed mixed fixture output streams");for(unsigned i=0;i<q.size();++i){small<<"@small"<<i<<'\n'<<q[i]<<"\n+\n"<<std::string(q[i].size(),'I')<<'\n';metadata<<i<<'\t'<<q[i]<<'\n';}for(unsigned i=0;i<384000;++i){const auto& x=q[i%q.size()];reads<<"@mix"<<i<<'\n'<<x<<"\n+\n"<<std::string(x.size(),'I')<<'\n';}reads.close();small.close();metadata.close();require(bool(reads)&&bool(small)&&bool(metadata),"fixed mixed fixture flush");std::cout<<"fixed384000 mixed8 emitted; no aligner run\n";
}

}
int main(int argc,char** argv){try{if(argc==3&&std::string(argv[1])=="--emit-fixture"){emitFixture(argv[2]);return 0;}require(argc==1,"splice test arguments");auto f=buildSplicePositive(std::filesystem::temp_directory_path()/"krinon-splice-pair/two-exon");initialSpliceOracle(f);projectionBoundaries(f);mapperLifetimeOracle(f);auto risk=build(std::filesystem::temp_directory_path()/"krinon-splice-pair/old-risk");continuationOracle(f,risk);riskAndPipelineOracle(risk,"named-natural");auto secondary=buildSecondary(std::filesystem::temp_directory_path()/"krinon-splice-pair/secondary",risk.negative);riskAndPipelineOracle(secondary,"isolated-secondary");auto twice=buildDouble(std::filesystem::temp_directory_path()/"krinon-splice-pair/double",risk.negative);riskAndPipelineOracle(twice,"two-mismatch-old21");return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
