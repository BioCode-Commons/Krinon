#include "../../seed_search/interleaved_search.hpp"
#define main old_pair_fixture_main
#include "anchor_pair.cpp"
#undef main
namespace {
void lookupOracle(const Fixture& f){
    std::vector<std::string> queries{"","A","AAAA","ACGT",std::string(255,'A')};
    std::mt19937 rng(22);
    for(unsigned i=0;i<500;++i){auto q=f.text.substr(rng()%4500,1+rng()%255);if(i%3==0)q=mutate(q,{unsigned(rng()%q.size())});if(i%2)q=rc(q);if(q.find('N')==q.npos)queries.push_back(q);}
    for(auto cap:{0u,1u,3u,10000u}){
        auto c=defaultStarSeedConfig();c.seedMultimapNmax=cap;KrinonSeedSearch search(f.index,f.ref,f.ext,c);
        for(const auto& q:queries){auto read=prepareSingleFastq("@lookup",q,std::string(q.size(),'I'),0);auto view=std::span(read.mapping.view().encoded[0]);
            const auto expected=InterleavedLookup::scalarOracle(search,view);InterleavedLookup state(search,view);unsigned steps=0;while(!state.advance())require(++steps<1000,"bounded lookup progress");const auto actual=state.result();
            require(actual.length==expected.length&&actual.suffixes.begin==expected.suffixes.begin&&actual.suffixes.end==expected.suffixes.end,"exact scalar raw interval including truncation");
            std::uint64_t longest=0,count=0,first=0;for(std::uint64_t rank=0;rank<f.index->suffixArray().size();++rank){const auto p=f.index->suffixArray()[rank];std::uint64_t n=0;while(n<view.size()&&p+n<f.physical.size()&&unsigned(view[n])==f.physical[p+n])++n;if(n>longest){longest=n;count=0;first=rank;}if(n==longest)++count;}
            require(actual.length==longest,"independent brute longest");if(longest){require(actual.suffixes.end-actual.suffixes.begin<=count,"truncated interval count lower bound");if(count<=cap)require(actual.suffixes.begin==first&&actual.suffixes.end-first==count,"independent exact raw interval");}
        }
    }
    std::cout<<"lookup oracle "<<queries.size()*4<<" exact raw intervals passed\n";
}
void naturalOracle(const Fixture& f){
    std::vector<std::string> queries{"",std::string(90,'N'),f.negative,rc(f.negative),f.text.substr(700,255),bases(f.ref->synthetic().first(32))};
    std::mt19937 rng(2201);for(unsigned i=0;i<300;++i){auto q=f.text.substr(700+rng()%250,12+rng()%244);if(i%3)q=mutate(q,{unsigned(rng()%q.size())});if(i%2)q=rc(q);if(i%7==0)q[q.size()/2]='N';queries.push_back(q);}
    std::size_t maximum=0;
    for(auto cap:{0u,1u,10000u}){
        auto c=defaultStarSeedConfig();c.seedMultimapNmax=cap;KrinonSeedSearch search(f.index,f.ref,f.ext,c);InterleavedFrame frame;
        SuffixSeedSearchResult expected,actual;
        for(unsigned i=0;i<queries.size();++i){const auto& q=queries[i];auto read=prepareSingleFastq("@natural",q,std::string(q.size(),'I'),i);const auto& view=read.mapping.view();
            CheckCallback oldContext{f,view},newContext{f,view};AnchorUniqueProbe old,now;old.callback=now.callback=decline;old.context=&oldContext;now.context=&newContext;old.stop_on_accept=now.stop_on_accept=true;
            auto a=search.searchAnchorPair(view,expected,old);auto task=search.searchInterleaved(frame,view,actual,now);require(bool(task),"bounded coroutine frame allocation");unsigned steps=0;while(!task.done()){task.advance();require(++steps<100000,"natural progress");}
            require(statusText(a)==statusText(task.result()),"natural status");require(seedSnapshot(expected)==seedSnapshot(actual),"natural native piece/prefix/counter order");
            require(old.reason==now.reason&&old.whole.reason==now.whole.reason&&old.whole.initial_queries==now.whole.initial_queries&&bool(old.whole.hit)==bool(now.whole.hit)&&old.prefix==now.prefix&&old.raw_begin==now.raw_begin&&old.raw_end==now.raw_end&&oldContext.calls==newContext.calls,"natural probe and callback facts");
            require(old.pair.initial_queries[0]==now.pair.initial_queries[0]&&old.pair.initial_queries[1]==now.pair.initial_queries[1]&&old.pair.prefetched==now.pair.prefetched&&old.pair.reused==now.pair.reused&&old.pair.unused==now.pair.unused&&old.pair.consumed_by==now.pair.consumed_by,"natural reverse reuse");
            maximum=std::max(maximum,frame.used);task.reset();require(!frame.active,"frame recycling");
        }
    }
    std::cout<<"natural queries="<<queries.size()*3<<" maximum frame="<<maximum<<" bytes passed\n";
}
}
int main(int argc,char** argv){try{auto f=build(std::filesystem::temp_directory_path()/"krinon-interleaved-search");if(argc==2&&std::string_view(argv[1])=="--k14"){KrinonExtensionBackend backend({14,16});f.ext=std::static_pointer_cast<const KrinonSearchExtension>(checked(backend.build({},f.index,f.ref)));require(f.ext->config().kmer_bases==14,"actual production k14");std::cout<<"actual k14 physical_bases="<<f.physical.size()<<std::endl;}lookupOracle(f);naturalOracle(f);std::cout<<"interleaved search oracle passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
