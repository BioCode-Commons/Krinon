#include "../../seed_search/krinon_fmd_forward.hpp"
#include <algorithm>
#include <bit>
#include <iostream>
#include <random>
#include <stdexcept>
using namespace krinon::star2711b;
namespace {
void check(bool b,const char* m){if(!b)throw std::runtime_error(m);}
unsigned encode(std::span<const std::uint8_t> data,unsigned n=8){unsigned value=0;bool stopped=false;
 for(unsigned i=0;i<n;++i){stopped=stopped||i>=data.size()||data[i]>=4;value=value*4+(stopped?3:data[i]);}return value;}
struct Fixture {std::vector<std::uint8_t> text,keys;std::vector<std::uint64_t> positions;PackedSuffixArray sa;};
Fixture make(std::vector<std::vector<std::uint8_t>> words){Fixture f;
 for(const auto& word:words){f.positions.push_back(f.text.size());f.text.insert(f.text.end(),word.begin(),word.end());f.text.insert(f.text.end(),20,5);}
 std::sort(f.positions.begin(),f.positions.end(),[&](auto a,auto b){return std::lexicographical_compare(f.text.begin()+a,f.text.end(),f.text.begin()+b,f.text.end());});
 f.sa=PackedSuffixArray(f.positions,f.text.size());for(auto p:f.positions){auto v=encode(std::span(f.text).subspan(p+3));f.keys.push_back(v&255);f.keys.push_back(v>>8);}return f;}
FmdSaResult brute(const Fixture& f,std::span<const BaseCode> q){FmdSaResult out{};
 for(unsigned rank=0;rank<f.positions.size();++rank){auto p=f.positions[rank];unsigned length=0;
  while(length<q.size() && p+length<f.text.size() && unsigned(q[length])<4 && f.text[p+length]==unsigned(q[length]))++length;
  if(length>out.length)out={length,{rank,rank+1}};else if(length==out.length)out.suffixes.end=rank+1;}
 return out;}
void property(){std::uint64_t cases=0;
 for(unsigned raw=0;raw<1296;++raw){std::array<std::uint8_t,8> word{};auto value=raw;for(unsigned i=0;i<4;++i){word[i]=value%6;value/=6;}
  const auto stored=encode(word);
  for(unsigned qcode=0;qcode<256;++qcode){std::array<std::uint8_t,8> q{};value=qcode;for(unsigned i=0;i<4;++i){q[i]=value%4;value/=4;}
   const auto target=encode(q);const bool less=std::lexicographical_compare(word.begin(),word.end(),q.begin(),q.end());const bool greater=std::lexicographical_compare(q.begin(),q.end(),word.begin(),word.end());
   if(stored<target)check(less,"strict smaller saturated key reversed suffix order");if(stored>target)check(greater,"strict greater saturated key reversed suffix order");
   for(unsigned m=1;m<=8;++m){unsigned prefix=0;for(unsigned i=0;i<m;++i)prefix=prefix*4+q[i];const std::uint32_t low=prefix<<(2*(8-m)),high=(prefix+1)<<(2*(8-m));
    bool match=std::equal(word.begin(),word.begin()+m,q.begin());const bool in=stored>=low && stored<high;
    if(match)check(in,"truncated prefix omitted true key");if(in && !match)check(std::lexicographical_compare(q.begin(),q.begin()+m,word.begin(),word.begin()+m),"truncated-key collision precedes true matches");}
   ++cases;
  }
 }
 for(unsigned m=1;m<=8;++m){unsigned all=0;for(unsigned i=0;i<m;++i)all=all*4+3;check(((all+1)<<(2*(8-m)))==65536,"exclusive all-T upper bound overflow");}
 std::cout<<"independent strict-order/truncated-prefix comparisons="<<cases<<'\n';
}
void domains(){std::mt19937 rng(141206);unsigned cases=0;
 for(unsigned trailing=0;trailing<=8;++trailing)for(unsigned copies:{0u,1u,2u,8u})for(unsigned trial=0;trial<10;++trial){
  std::array<BaseCode,8> tail;for(auto& b:tail)b=static_cast<BaseCode>(rng()%4);if(trailing<8)tail[7-trailing]=static_cast<BaseCode>(rng()%3);for(unsigned i=8-trailing;i<8;++i)tail[i]=BaseCode::T;
  std::vector<std::vector<std::uint8_t>> words;
  for(unsigned j=0;j<copies;++j){std::vector<std::uint8_t> w{0,1,2};for(auto b:tail)w.push_back(unsigned(b));words.push_back(w);}
  for(unsigned i=8-trailing;i<8;++i)for(unsigned stop:{4u,5u}){std::vector<std::uint8_t> w{0,1,2};for(unsigned j=0;j<i;++j)w.push_back(unsigned(tail[j]));w.push_back(stop);words.push_back(w);}
  for(unsigned j=0;j<17;++j){std::vector<std::uint8_t> w{0,1,2};for(unsigned i=0;i<8;++i)w.push_back(rng()%6);words.push_back(w);}
  auto f=make(words);const SuffixInterval domain{0,f.sa.size()};
  for(unsigned m=0;m<=8;++m){FmdForwardStatistics stats;auto got=exactFmdForwardKey(f.keys,f.sa,f.text,domain,3,tail,m,&stats);
   std::vector<BaseCode> q{BaseCode::A,BaseCode::C,BaseCode::G};q.insert(q.end(),tail.begin(),tail.begin()+m);auto want=brute(f,q);
   unsigned prefix=0;for(unsigned i=0;i<m;++i)prefix=prefix*4+unsigned(tail[i]);const auto lo=prefix<<(2*(8-m)),hi=(prefix+1)<<(2*(8-m));
   std::uint64_t insertion=0,raw_count=0;for(unsigned r=0;r<f.sa.size();++r){const auto key=unsigned(f.keys[2*r])|(unsigned(f.keys[2*r+1])<<8);insertion+=key<lo;raw_count+=key>=lo && key<hi;}
   if(want.length==3+m){check(got.kind==FmdForwardKeyKind::Exact && got.suffixes.begin==want.suffixes.begin && got.suffixes.end==want.suffixes.end,"exact truncated domain differs from brute");}
   else {check(got.kind==(raw_count?FmdForwardKeyKind::FilteredEmpty:FmdForwardKeyKind::Absent),"raw absent/collision empty distinction wrong");}
   if(got.kind==FmdForwardKeyKind::Absent){check(got.insertion==insertion,"raw absent insertion wrong");check(stats.key_probes[0]<=std::bit_width(f.sa.size()),"absent key performed upper bound");}
   if(raw_count==1 && m){check(stats.raw_singletons[0]==1 && !stats.raw_multiple[0],"unique raw key used duplicate upper bound");check(stats.key_probes[0]<=std::bit_width(f.sa.size())+1,"unique key searched unnecessary upper bound");check(stats.validation_sa_probes[0]<=1,"raw singleton validated more than once");}
   if(m && tail[m-1]!=BaseCode::T)check(stats.validation_sa_probes[0]==0,"fully certified key read SA/ref");
  }
  ++cases;
 }
 // Artificial EOF follows the physical-index contract: missing text is a
 // virtual padding symbol after T, not a C-string terminator before A.
 Fixture eof;eof.text={0,1,2,3};eof.positions={0};eof.sa=PackedSuffixArray(eof.positions,eof.text.size());eof.keys={255,255};std::array<BaseCode,8> t;t.fill(BaseCode::T);
 check(exactFmdForwardKey(eof.keys,eof.sa,eof.text,{0,1},3,t).kind==FmdForwardKeyKind::FilteredEmpty,"EOF accepted as all-T");
 auto all=make({{0,1,2,3,3,3,3,3,3,3,3}});auto result=exactFmdForwardKey(all.keys,all.sa,all.text,{0,1},3,t);check(result.kind==FmdForwardKeyKind::Exact,"0xffff was used as sentinel");
 std::cout<<"independent exact short/full key domains="<<cases<<" with 9 prefix lengths each\n";
}
void absentCases(){unsigned cases=0;
 for(unsigned m=0;m<8;++m)for(unsigned side=0;side<3;++side)for(unsigned n:{2u,8u,64u})for(unsigned length:{11u,12u,255u,256u,650u,651u,900u})for(unsigned subset=0;subset<2;++subset){
  std::vector<BaseCode> q(length,BaseCode::C);q[0]=BaseCode::A;q[1]=BaseCode::C;q[2]=BaseCode::G;
  std::vector<std::vector<std::uint8_t>> words(n,std::vector<std::uint8_t>(14,1));
  for(unsigned j=0;j<n;++j){auto& w=words[j];w[0]=0;w[1]=1;w[2]=2;w[3+m]=side==0?2:side==1?0:(j%2?2:0);if(subset && m && j<n/2)w[3+m/2]=w[3+m];}
  auto f=make(words);const auto want=brute(f,q);check(want.length==3+m,"absent fixture failed planned longest length");FmdForwardStatistics lookup_stats;
  auto raw=exactFmdForwardKey(f.keys,f.sa,f.text,{0,f.sa.size()},3,std::span<const BaseCode,8>(q.data()+3,8),8,&lookup_stats);
  check(raw.kind==FmdForwardKeyKind::Absent,"absent fixture has equal key");
  std::vector<SuffixSeedPrefix> prefixes(q.size()+1,{UINT64_MAX,17,19});FmdForwardStatistics stats;
  auto got=finishFmdForwardAbsent(f.keys,f.sa,f.text,q,{0,f.sa.size()},3,raw.insertion,prefixes,1,&stats);
  check(got.length==want.length && got.suffixes.begin==want.suffixes.begin && got.suffixes.end==want.suffixes.end,"absent longest lost complete duplicate interval");
  check(stats.neighbor_sa_probes==(side==2?2:1) && stats.short_key_intervals==m,"absent probed extra neighbors or repeated short lengths");
  for(unsigned i=0;i<prefixes.size();++i){const auto r=q.size()-i;const auto p=prefixes[i];if(r<3){check(p.length==UINT64_MAX && p.begin==17 && p.end==19,"changed global short prefix sentinel");continue;}
   auto expected=brute(f,std::span(q).first(r));if(expected.length!=r)check(!p.length && !p.begin && !p.end,"absent requested prefix not empty");else check(p.length==r && p.begin==expected.suffixes.begin && p.end==expected.suffixes.end,"absent short prefix not whole domain");}
  std::array<SuffixSeedPrefix,4> repeated;auto again=finishFmdForwardAbsent(f.keys,f.sa,f.text,q,{0,f.sa.size()},3,raw.insertion,repeated,0);
  check(again.length==want.length,"stride0 changed absent longest");for(auto p:repeated)check(!p.length && !p.begin && !p.end,"stride0 requested absent full query not empty");
  ++cases;
 }
 std::cout<<"absent endpoint/interior, L=k..k+7, full duplicate domains, all prefixes, stride0, long-query cases="<<cases<<'\n';
}
}
int main(){try{property();domains();absentCases();}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
