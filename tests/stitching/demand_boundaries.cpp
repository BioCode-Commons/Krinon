#include "demand_oracle.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../runtime/defaults.hpp"
#include <iostream>
#include <set>
using namespace krinon::star2711b;
using namespace krinon_stitch;
namespace kd=krinon_demand;
namespace {
void check(bool value,const char* message){if(!value)throw std::runtime_error(message);}
template<class T>T take(Result<T> value){if(auto* e=std::get_if<Failure>(&value))throw std::runtime_error(e->message);return std::get<T>(std::move(value));}
void ok(Status value){if(auto* e=std::get_if<Failure>(&value))throw std::runtime_error(e->message);}
std::uint64_t seen_paths=0,rejected=0,built=0;std::set<unsigned> rows;unsigned last_seed=0;bool pruned=false;
void observe(const kd::Event& e){
 if(e.kind==kd::Event::Window){rows.clear();last_seed=0;pruned=false;return;}
 if(e.kind==kd::Event::Path){check(e.seed>=last_seed,"topological visit reordered");last_seed=e.seed;pruned=false;++seen_paths;}
 if(e.kind==kd::Event::Rejected){pruned=true;++rejected;}
 if(e.kind==kd::Event::Row){check(rows.insert(e.seed).second,"row constructed twice");++built;}
 if(e.kind==kd::Event::Finished)check(!pruned,"pruned path was finished");
 if(e.kind==kd::Event::Expanded){check(!pruned&&rows.contains(e.seed),"unbuilt/pruned row followed");check(e.detail>e.seed,"non-topological edge");}
}
WindowSeed seed(unsigned r,unsigned g,unsigned n){return {{r},{g},n,1,false,MateId::First,{}};}
}
int main(){try{
 auto bases=std::make_shared<std::vector<BaseCode>>(4096,BaseCode::GenomePadding);std::fill_n(bases->begin(),4000,BaseCode::A);std::fill(bases->begin()+450,bases->begin()+500,BaseCode::C);
 auto store=std::make_shared<GenomeStorage>();store->sequence_storage=bases;store->forward=*bases;store->metadata={{{{0},"chr",{0},4000}},{4096},"demand-boundary"};auto reference=std::make_shared<GenomeReferenceData>(store,std::vector<SjdbEntry>{},std::vector<BaseCode>{},0);
 auto config=defaultStarSingleStitchConfig();config.common.alignSJoverhangMin=0;config.common.alignSJDBoverhangMin=0;config.common.alignSplicedMateMapLmin=0;config.common.alignSplicedMateMapLminOverLmate=0;config.common.alignSoftClipAtReferenceEnds=true;config.common.outFilterMultimapScoreRange=0;auto score=defaultStarScoreConfig();score.sjdbScore=0;score.scoreGenomicLengthLog2scale=0;
 const CompatibilityLimits limits{650,1024,20,10000,255};const WorkspaceBudget budget{UINT64_MAX,128};auto finder=take(makeKrinonDemandSingleStitcher(reference));auto legacy=take(makeKrinonSingleStitcher(reference));auto view=reference->view();
 kd::observer=observe;auto w=take(finder->createWorkspace(config,score,view,limits,budget));check(kd::activeWorkspace(*w),"default config silently fell back");
 auto read=prepareSingleFastq("@one",std::string(100,'A'),std::string(100,'I'),0);AlignmentWindow window{};window.alive=true;window.seeds={seed(0,100,100),seed(50,500,10),seed(60,510,10),seed(70,520,10)};WindowBatch batch{view.generation,{window},{}};CandidateSet out;
 ok(finder->stitchSingle(read.mapping,batch,view,config,score,*w,out));check(rejected>0&&built<window.seeds.size(),"bound did not eliminate rows");check(kd::mateScores(*w)->at(0)==100,"window score retention changed");verifyDemandDescendants(*reference,read.mapping.view(),window,{config.common,score,{config.force_end_extension,{}}});
 // Equality is competitive: every flank is all-match, so each initial U == incumbent.
 window.seeds={seed(0,100,100),seed(50,200,10),seed(60,210,10)};batch.windows={window};const auto before=rejected;
 ok(finder->stitchSingle(read.mapping,batch,view,config,score,*w,out));check(rejected==before,"U==threshold was pruned");
 window.last_anchor=2;window.seeds={seed(0,100,10),seed(10,110,10),seed(20,120,10)};batch.windows={window};ok(finder->stitchSingle(read.mapping,batch,view,config,score,*w,out));
 kd::observer=nullptr;
 for(const auto b:{WorkspaceBudget{0,128},WorkspaceBudget{UINT64_MAX,127},WorkspaceBudget{1024,128}}){auto a=finder->createWorkspace(config,score,view,limits,b),c=legacy->createWorkspace(config,score,view,limits,b);check(a.index()==c.index(),"budget fallback status differs");if(auto* x=std::get_if<std::unique_ptr<StageWorkspace>>(&a))check(!kd::activeWorkspace(**x),"nondefault budget used demand");}
 auto positive=score;positive.scoreGap=1;auto old=take(finder->createWorkspace(config,positive,view,limits,budget));check(!kd::activeWorkspace(*old),"positive gap not routed to legacy");
 auto invalid=read.mapping.view();invalid.budget.mismatch_limit=101;auto typed=SingleMappingRead::fromPrepared(std::move(invalid));ok(finder->stitchSingle(typed,batch,view,config,score,*w,out));check(!kd::activeWorkspace(*w),"unsupported geometry/budget did not switch to old module");
 // Reference boundary, N, spacer and forced-end cases use independent full scans.
 for(unsigned variant=0;variant<4;++variant){auto r=read.mapping.view();if(variant==1)r.encoded[0][48]=BaseCode::N;if(variant==2)r.encoded[0][48]=BaseCode::MateSpacer;if(variant==3)r.encoded[0][48]=BaseCode::GenomePadding;
 AlignmentWindow example{};example.alive=true;example.seeds={seed(50,1,3),seed(60,20,4),seed(80,40,4)};
 for(auto force:{false,true})for(auto bonus:{-2,0,2}){auto c=config;c.force_end_extension={force,force};auto sc=score;sc.sjdbScore=bonus;verifyDemandDescendants(*reference,r,example,{c.common,sc,{c.force_end_extension,{}}});}}
 // At the block cap no join can collect another positive reward.
 HistoryPool histories;ExtensionCache extensions;TransitionCache transitions;histories.reset();extensions.reset();transitions.reset();AlignmentWindow cap{};cap.alive=true;for(unsigned i=0;i<21;++i)cap.seeds.push_back(seed(i,100+i*10,1));
 auto short_read=prepareSingleFastq("@cap",std::string(21,'A'),std::string(21,'I'),0);Settings settings{config.common,score};settings.score.sjdbScore=2;TransitionEngine engine(*reference,short_read.mapping.view(),cap,settings,histories,extensions,transitions);PathState path=initialPath(cap,0);
 for(unsigned i=1;i<20;++i){path.last.following={1,1,1,0,0};path.history=histories.append(path.history,path.last);path.last={i,100+i*10,1,absent,0,{}};++path.blocks;path.last_seed=i;path.read_end=i;path.genome_end=100+i*10;++path.score;}
 PathState next;check(!engine.join(path,20,geometry(cap.seeds[19],cap.seeds[20]),next),"block capacity extended");const auto done=finishPathForOracle(path,engine);check(done&&*done<=kd::pathUpper(path,21,21,2,0),"block-cap upper underestimates finish");
 std::cout<<"demand boundaries: paths="<<seen_paths<<" rejected="<<rejected<<" rows="<<built<<"; fallback/equality/anchor/N/padding/forced/block cap passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
