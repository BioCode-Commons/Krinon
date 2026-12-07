#include "../../seed_search/krinon_fmd_jump.hpp"
#include <algorithm>
#include <iostream>
#include <random>
#include <stdexcept>
using namespace krinon::star2711b;
void check(bool b,const char* m){if(!b)throw std::runtime_error(m);}
int main(){try {
 std::mt19937 rng(131206);unsigned cases=0;
 for(unsigned trailing=0;trailing<=8;++trailing)for(unsigned true_count:{0u,1u,2u,8u})for(unsigned trial=0;trial<20;++trial){
  constexpr unsigned k=3;std::array<BaseCode,8> tail;
  for(unsigned i=0;i<8;++i)tail[i]=static_cast<BaseCode>(rng()%4);
  if(trailing<8)tail[7-trailing]=static_cast<BaseCode>(rng()%3);
  for(unsigned i=8-trailing;i<8;++i)tail[i]=BaseCode::T;
  std::vector<std::vector<std::uint8_t>> words;
  for(unsigned j=0;j<true_count;++j){std::vector<std::uint8_t> w(k,1);for(auto b:tail)w.push_back(unsigned(b));w.push_back(rng()%4);words.push_back(w);}
  for(unsigned i=8-trailing;i<8;++i)for(unsigned terminator:{4u,5u}){
   std::vector<std::uint8_t> w(k,1);for(unsigned j=0;j<i;++j)w.push_back(unsigned(tail[j]));w.push_back(terminator);w.push_back(0);words.push_back(w);}
  for(unsigned j=0;j<15;++j){std::vector<std::uint8_t> w(k,1);for(unsigned i=0;i<8;++i)w.push_back(rng()%6);words.push_back(w);}
  std::vector<std::uint8_t> text;std::vector<std::uint64_t> positions;
  for(auto& w:words){positions.push_back(text.size());text.insert(text.end(),w.begin(),w.end());text.insert(text.end(),20,5);}
  std::sort(positions.begin(),positions.end(),[&](auto a,auto b){return std::lexicographical_compare(text.begin()+a,text.end(),text.begin()+b,text.end());});
  PackedSuffixArray sa(positions,text.size());std::vector<std::uint8_t> keys;std::vector<unsigned> values;
  for(auto p:positions){unsigned value=0;bool stop=false;
   for(unsigned i=0;i<8;++i){stop=stop||p+k+i>=text.size()||text[p+k+i]>=4;value=value*4+(stop?3:text[p+k+i]);}
   values.push_back(value);keys.push_back(value&255);keys.push_back(value>>8);}
  check(std::is_sorted(values.begin(),values.end()),"saturated key order differs from true suffix order");
  SuffixInterval want{};bool seen=false,ended=false;unsigned code=0;for(auto b:tail)code=code*4+unsigned(b);
  bool collision_seen=false;
  for(unsigned rank=0;rank<sa.size();++rank){bool match=true;for(unsigned i=0;i<8;++i)match=match && positions[rank]+k+i<text.size() && text[positions[rank]+k+i]==unsigned(tail[i]);
   if(values[rank]==code){if(!match)collision_seen=true;else check(!collision_seen,"true matches are not prefix of equal-key domain");}
   if(match){check(!ended,"true prefix interval not contiguous");if(!seen)want.begin=rank;seen=true;want.end=rank+1;}else if(seen)ended=true;}
  FmdJumpStatistics stats;auto got=exactFmdJump(keys,sa,text,{0,sa.size()},k,tail,&stats);
  check(got.begin==want.begin && got.end==want.end,"jump exact endpoints differ from independent scan");
  if(trailing==0)check(stats.sa_probes[0]==0 && stats.characters[0]==0,"cert8 performed SA/reference validation");
  check(stats.sa_probes[0]<=2+8*sizeof(std::size_t),"correction scanned equal-key interval");
  ++cases;
 }
 // Equal-key collision at physical EOF: allT must not treat missing bases as T.
 std::vector<std::uint8_t> text{1,1,1,3};std::vector<std::uint64_t> positions{0};PackedSuffixArray sa(positions,text.size());
 std::array<std::uint8_t,2> keys{255,255};std::array<BaseCode,8> all_t;all_t.fill(BaseCode::T);
 auto absent=exactFmdJump(keys,sa,text,{0,1},3,all_t);check(absent.begin==absent.end,"physical EOF accepted as T");
 std::cout<<cases<<" independent saturated-key domains: trailingT0..8, N/pad, zero/one/many matches, prefix monotonicity, certificate, physical EOF\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
