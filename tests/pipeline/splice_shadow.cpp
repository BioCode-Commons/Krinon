#define main original_splice_shadow_main
#include "../../tools/trace/splice_pair_shadow.cpp"
#undef main
int main(){try{
 Counts c;c.reads=1;c.accepted=1;c.seed=1000;c.window=100;c.stitch=100;c.remaining=500;c.eligible_window=100;c.eligible_stitch=100;c.accepted_delivery=100;c.guard=20;c.reverse_lookup=30;c.callback=40;c.dispatch=10;c.management=50;std::ostringstream out;writeCounts(out,c);const auto s=out.str();if(s.find("\"G_ns\":600")==std::string::npos||s.find("\"E_ns\":150")==std::string::npos||s.find("\"net_ns\":450")==std::string::npos||s.find("\"baseline_three_stage_ns\":1100")==std::string::npos)throw std::runtime_error("shadow exact nested cost formula");
 c.remaining=0;c.eligible_window=0;c.eligible_stitch=0;bool failed=false;try{std::ostringstream x;writeCounts(x,c);}catch(const std::runtime_error&){failed=true;}if(!failed)throw std::runtime_error("shadow negative accounting must fail");
 Capture capture;capture.audit.timing_valid=false;failed=false;try{Counts x;x.add(capture,false);}catch(const std::runtime_error&){failed=true;}if(!failed)throw std::runtime_error("invalid nested timer must fail");
 std::ostringstream candidate;CandidateSet set{};set.generation={17};set.windows.push_back({{3},{{0},{1}}});candidates(candidate,set);if(candidate.str().find("\"windows\":[[3,0,1]]")==std::string::npos)throw std::runtime_error("complete ordered window evidence");
 std::ostream broken(nullptr);SpliceWindowEvidence windows{broken,{0,7}};auto status=writeSpliceWindows(&windows,nullptr);auto* e=std::get_if<Failure>(&status);if(!e||e->kind!=ErrorKind::Io||!e->fragment||e->fragment->ordinal!=7)throw std::runtime_error("window evidence I/O failure attribution");
 std::ofstream full("/dev/full");full<<"failure";if(!std::holds_alternative<Failure>(closeAnchorEvidenceStream(full,"test")))throw std::runtime_error("stream flush failure must propagate");
 std::ostringstream effects;FragmentEffects f{};f.fragment={0,13};f.statistics.reads=1;f.statistics.splices_by_motif[2]=1;f.junctions.ordered.push_back({{{100},50},Strand::Minus,Motif::CT_AC,0,14,true});f.quality.by_mate[0].push_back({73,60});effectFacts(effects,f);if(effects.str().find("[100,50,2,2,0,14,1]")==std::string::npos||effects.str().find("[[73,60]]")==std::string::npos)throw std::runtime_error("streamed full effects fields");
 std::cout<<"shadow21 cost arithmetic, complete candidates/windows/effects, stream failures passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
