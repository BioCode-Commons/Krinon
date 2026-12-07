// Deliberate test-only pool fault injection; no production capacity knob or second graph.
#include "../../stitching/krinon_demand_stitch.cpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../runtime/defaults.hpp"
#include <stdexcept>
using namespace krinon::star2711b;
namespace kd=krinon_demand;
template<class T>T take(Result<T> r){if(auto* f=std::get_if<Failure>(&r))throw std::runtime_error(f->message);return std::get<T>(std::move(r));}
int main(){try{
 auto bases=std::make_shared<std::vector<BaseCode>>(2048,BaseCode::A);auto storage=std::make_shared<GenomeStorage>();storage->sequence_storage=bases;storage->forward=*bases;storage->metadata={{{{0},"chr",{0},2000}},{2048},"pool"};auto ref=std::make_shared<GenomeReferenceData>(storage,std::vector<SjdbEntry>{},std::vector<BaseCode>{},0);
 auto cfg=defaultStarSingleStitchConfig();auto score=defaultStarScoreConfig();auto maker=take(makeKrinonDemandSingleStitcher(ref));const CompatibilityLimits limits{650,1024,20,10000,255};auto base=take(maker->createWorkspace(cfg,score,ref->view(),limits,{UINT64_MAX,128}));auto* w=dynamic_cast<kd::DemandWorkspace*>(base.get());if(!w)throw std::runtime_error("not demand workspace");
 w->graph.reset();krinon_stitch::Settings settings{cfg.common,score};settings.force[0]=cfg.force_end_extension;w->graph=std::make_unique<kd::GraphWorkspace>("test",settings,"test-pool",true);w->graph->preallocate({8ULL<<20,128});
 auto input=prepareSingleFastq("@pool",std::string(40,'A'),std::string(40,'I'),0);AlignmentWindow window{};window.alive=true;window.seeds.assign(16384,WindowSeed{{0},{100},20,1,true,MateId::First,{}});WindowBatch windows{ref->view().generation,{window},{}};CandidateSet result;
 auto failed=maker->stitchSingle(input.mapping,windows,ref->view(),cfg,score,*base,result);auto* error=std::get_if<Failure>(&failed);if(!error||error->kind!=ErrorKind::Capacity||!result.candidates.empty()||!kd::activeWorkspace(*base))throw std::runtime_error("demand pool exhaustion did not report Capacity");
 windows.windows[0].seeds.resize(3);auto status=maker->stitchSingle(input.mapping,windows,ref->view(),cfg,score,*base,result);if(std::holds_alternative<Failure>(status)||result.candidates.empty())throw std::runtime_error("workspace failed to reset after exhaustion");
 std::cout<<"demand own pool Capacity and post-failure reset passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
