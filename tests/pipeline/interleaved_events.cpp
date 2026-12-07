#include "../../seed_search/interleaved_search.hpp"
#include "../../seed_search/interleaved_test_events.hpp"
#define main old_pair_fixture_main
#include "anchor_pair.cpp"
#undef main
namespace {
struct Callback {CheckCallback check;unsigned decision;};
Result<AnchorUniqueDecision> callback(void* context,const AnchorUniqueHit& hit){auto& c=*static_cast<Callback*>(context);auto checked=decline(&c.check,hit);if(std::holds_alternative<Failure>(checked))return checked;return c.decision?AnchorUniqueDecision::Accept:AnchorUniqueDecision::Decline;}
void eventsOracle(const Fixture& f){
 std::vector<std::string> qs{f.text.substr(700,90),mutate(f.text.substr(700,90),{60}),mutate(rc(f.text.substr(700,90)),{60,70}),f.negative,rc(f.negative),std::string(90,'N'),f.text.substr(3895,50),std::string(255,'A')};
 std::mt19937 rng(2204);for(unsigned i=0;i<32;++i){auto q=f.text.substr(700+i,150);for(unsigned j=8;j<q.size();j+=19)q[j]="ACGT"[(i+j)%4];if(i%3==0)q[70]='N';qs.push_back(q);}
 for(auto [L,P]:{std::pair{65u,33u},{150u,75u},{255u,127u},{255u,128u}})for(bool reverse:{false,true}){auto q=f.text.substr(700,L);if(reverse)q=rc(q);qs.push_back(mutate(q,{P}));}
 std::array<unsigned,5> sites{};unsigned postconditions=0;unsigned total=0,reusePrefix=0,reuseDirection=0,whole=0,pair=0,capacity=0;std::size_t maxFrame=0;
 for(unsigned mode=0;mode<5;++mode){auto config=defaultStarSeedConfig();if(mode==2||mode==3)config.seedPerReadNmax=mode-2;if(mode==4)config.seedSearchLmax=20;KrinonSeedSearch search(f.index,f.ref,f.ext,config);
  for(std::size_t batch=0;batch<qs.size();batch+=4){
   std::array<std::optional<PreparedSingleRead>,4> reads;std::array<InterleavedFrame,4> frames;std::array<InterleavedSearchTask,4> tasks;std::array<SuffixSeedSearchResult,4> expected,actual;std::array<AnchorUniqueProbe,4> old,now;std::array<std::unique_ptr<Callback>,4> contexts,oldContexts;std::array<std::vector<test_events::Event>,4> oldEvents,events;std::array<Status,4> statuses;const auto n=std::min<std::size_t>(4,qs.size()-batch);
   for(unsigned lane=0;lane<n;++lane){const auto& q=qs[batch+lane];reads[lane].emplace(prepareSingleFastq("@event",q,std::string(q.size(),'I'),batch+lane));const auto& view=reads[lane]->mapping.view();contexts[lane]=std::make_unique<Callback>(Callback{{f,view},mode==1});oldContexts[lane]=std::make_unique<Callback>(Callback{{f,view},mode==1});old[lane].callback=now[lane].callback=callback;old[lane].context=oldContexts[lane].get();now[lane].context=contexts[lane].get();old[lane].stop_on_accept=now[lane].stop_on_accept=true;test_events::active=&oldEvents[lane];statuses[lane]=search.searchAnchorPair(view,expected[lane],old[lane]);tasks[lane]=search.searchInterleaved(frames[lane],view,actual[lane],now[lane]);require(bool(tasks[lane]),"event arena allocation");}
   bool running=true;while(running){running=false;for(unsigned lane=0;lane<n;++lane)if(!tasks[lane].done()){test_events::active=&events[lane];tasks[lane].advance();running=true;}}
   test_events::active=nullptr;
   for(unsigned lane=0;lane<n;++lane){for(const auto& e:events[lane])if(e.kind==4)++sites.at(e.fields[0]);postconditions+=now[lane].reason==AnchorUniqueReason::Postcondition;require(now[lane].reason==old[lane].reason,"callback decline postcondition continuation");require(events[lane]==oldEvents[lane],"every natural request/result/store/prefix event in exact order");require(statusText(statuses[lane])==statusText(tasks[lane].result())&&seedSnapshot(expected[lane])==seedSnapshot(actual[lane]),"event search final state/status");maxFrame=std::max(maxFrame,frames[lane].used);whole+=bool(now[lane].whole.hit);pair+=now[lane].accepted;reusePrefix+=now[lane].pair.consumed_by==1;reuseDirection+=now[lane].pair.consumed_by==2;capacity+=std::holds_alternative<Failure>(statuses[lane]);if(now[lane].whole.hit)require(events[lane].size()==3,"whole stops after one natural request/result");if(now[lane].accepted)require(std::none_of(events[lane].begin(),events[lane].end(),[](const auto& e){return e.kind==2;}),"pair accept before any store");++total;}
  }
 }
 std::cout<<"event coverage before assertion whole="<<whole<<" pair="<<pair<<" prefix="<<reusePrefix<<" direct="<<reuseDirection<<" capacity="<<capacity<<std::endl;
 std::cout<<"natural site counts";for(auto n:sites){std::cout<<' '<<n;require(n,"each of five natural query sites covered");}std::cout<<" postcondition_declines="<<postconditions<<std::endl;require(postconditions,"callback postcondition decline event coverage");
 require(whole&&pair&&reusePrefix&&reuseDirection&&capacity,"natural event branch coverage whole/pair/two reverse reuse/capacity");require(maxFrame<=4096,"event coroutine remains in fixed arena");std::cout<<"natural events reads="<<total<<" whole="<<whole<<" pair="<<pair<<" reusePrefix="<<reusePrefix<<" reuseDirection="<<reuseDirection<<" capacity="<<capacity<<" frame="<<maxFrame<<" passed\n";
 // Explicit query lengths, tiny-key miss and homopolymer intervals, plus one
 // fixed enumeration of reference-derived queries. The independent scalar is
 // the expected raw interval, not the new resume engine.
 auto sparse=buildSecondary(std::filesystem::temp_directory_path()/"krinon-event-sparse",f.negative);
 for(const auto* fixture:std::array<const Fixture*,2>{&f,&sparse}){
 for(auto cap:{0u,1u,10000u}){auto c=defaultStarSeedConfig();c.seedMultimapNmax=cap;KrinonSeedSearch search(fixture->index,fixture->ref,fixture->ext,c);for(unsigned i=0;i<400;++i){const auto L=i<6?std::array<unsigned,6>{1,3,4,13,14,15}[i]:1+i%255;auto q=i%3==0?std::string(L,'A'):fixture->text.substr(700+i%1000,L);if(i%5==0)q.back()='T';if(q.find('N')!=q.npos)continue;auto r=prepareSingleFastq("@branch",q,std::string(q.size(),'I'),i);const auto& query=r.mapping.view().encoded[0];const auto want=InterleavedLookup::scalarOracle(search,query);InterleavedLookup lookup(search,query);while(!lookup.advance()){}const auto got=lookup.result();require(got.length==want.length&&got.suffixes.begin==want.suffixes.begin&&got.suffixes.end==want.suffixes.end,"branch lookup exact old raw interval");}}
 }
 // Construct one absent key directly from the existing sparse directory.
 {std::uint64_t code=0;while(code<256&&sparse.ext->entry(code).count)++code;require(code<256,"sparse fixture has an absent k4 key");std::string q(14,'A');for(unsigned i=0;i<4;++i)q[i]="ACGT"[(code>>(2*(3-i)))&3];auto read=prepareSingleFastq("@missing",q,std::string(q.size(),'I'),0);KrinonSeedSearch search(sparse.index,sparse.ref,sparse.ext,defaultStarSeedConfig());const auto view=std::span(read.mapping.view().encoded[0]);const auto expected=InterleavedLookup::scalarOracle(search,view);InterleavedLookup lookup(search,view);while(!lookup.advance()){}const auto got=lookup.result();require(got.length==expected.length&&got.suffixes.begin==expected.suffixes.begin&&got.suffixes.end==expected.suffixes.end,"explicit absent directory raw interval");std::cout<<"explicit absent k4 code="<<code<<'\n';}
 std::cout<<"lookup branch mask="<<test_events::branches<<" expected=1023\n";require(test_events::branches==1023,"explicit directory/sample/tie/domain/LCP/truncation coverage");
}
}
int main(){try{auto f=build(std::filesystem::temp_directory_path()/"krinon-interleaved-events");eventsOracle(f);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
