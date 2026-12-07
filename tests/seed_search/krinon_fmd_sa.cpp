#include "../../seed_search/krinon_fmd_sa.hpp"
#include <algorithm>
#include <bit>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
using namespace krinon::star2711b;
namespace {
void check(bool okay,const char* message){if(!okay)throw std::runtime_error(message);}
struct Fixture {std::vector<std::uint8_t> genome;PackedSuffixArray sa;SuffixInterval domain;};
Fixture make(std::vector<std::vector<std::uint8_t>> words){
 std::vector<std::uint8_t> genome;std::vector<std::uint64_t> positions;
 words.insert(words.begin(),{0,0});words.push_back({3,3});
 for(const auto& w:words){positions.push_back(genome.size());genome.insert(genome.end(),w.begin(),w.end());genome.insert(genome.end(),20,5);}
 std::sort(positions.begin(),positions.end(),[&](auto a,auto b){return std::lexicographical_compare(genome.begin()+a,genome.end(),genome.begin()+b,genome.end());});
 auto sa=PackedSuffixArray(positions,genome.size());return {std::move(genome),std::move(sa),{1,positions.size()-1}};
}
FmdSaResult brute(const Fixture& f,std::span<const BaseCode> q){
 FmdSaResult result{};
 for(auto rank=f.domain.begin;rank<f.domain.end;++rank){auto pos=f.sa[rank];std::uint64_t m=0;
  while(m<q.size() && pos+m<f.genome.size() && static_cast<unsigned>(q[m])<4 && static_cast<unsigned>(q[m])==f.genome[pos+m])++m;
  if(m>result.length)result={m,{rank,rank+1}};else if(m==result.length)result.suffixes.end=rank+1;}
 return result;
}
bool equal(FmdSaResult a,FmdSaResult b){return a.length==b.length && a.suffixes.begin==b.suffixes.begin && a.suffixes.end==b.suffixes.end;}
void run(const Fixture& f,std::vector<BaseCode> q,std::uint64_t h,bool endpoints){
 const auto expected=brute(f,q);std::vector<SuffixSeedPrefix> prefixes(q.size()+1,{UINT64_MAX,731,977});FmdSaStatistics stats;
 const auto actual=solveFmdSa(f.sa,f.genome,q,f.domain,h,prefixes,1,&stats);
 check(equal(actual,expected),"helper longest interval differs from brute");
 check(stats.probes<=f.domain.end-f.domain.begin && stats.probes==std::popcount(stats.visited),"cache read same suffix twice");
 if(endpoints)check(stats.probes==2 && stats.endpoint_full+stats.endpoint_outside==1,"endpoint shortcut scanned interior");
 for(unsigned i=0;i<prefixes.size();++i){const auto r=q.size()-i;const auto& p=prefixes[i];
  if(r<h){check(p.length==UINT64_MAX && p.begin==731 && p.end==977,"helper changed prefix below known domain");continue;}
  const auto want=brute(f,std::span(q).first(r));
  if(want.length!=r)check(p.length==0 && p.begin==0 && p.end==0,"absent prefix not empty");
  else check(p.length==r && p.begin==want.suffixes.begin && p.end==want.suffixes.end,"helper prefix endpoints differ");}
 std::array<SuffixSeedPrefix,5> repeat{};FmdSaStatistics repeat_stats;
 check(equal(solveFmdSa(f.sa,f.genome,q,f.domain,h,repeat,0,&repeat_stats),expected),"stride0 changed longest");
 for(auto p:repeat){if(expected.length<q.size())check(!p.length && !p.begin && !p.end,"stride0 absent prefix differs");
  else check(p.length==q.size() && p.begin==expected.suffixes.begin && p.end==expected.suffixes.end,"stride0 repeated prefix differs");}
}
}
int main(){try{
 std::mt19937 rng(12062026);std::uint64_t cases=0;
 for(unsigned n:{2u,3u,4u,8u,16u,32u,64u})for(unsigned length:{2u,3u,16u,31u,64u,255u,256u,650u,651u,900u})for(unsigned mode=0;mode<10;++mode){
  const unsigned h=2;std::vector<std::vector<std::uint8_t>> words(n,std::vector<std::uint8_t>(length+2,0));
  std::vector<BaseCode> query(length,BaseCode::A);query[0]=BaseCode::A;query[1]=BaseCode::C;
  for(unsigned i=2;i<length;++i)query[i]=static_cast<BaseCode>(rng()%4);
  for(unsigned j=0;j<n;++j){auto& w=words[j];w[0]=0;w[1]=1;
   for(unsigned i=2;i<w.size();++i)w[i]=i<query.size()?static_cast<unsigned>(query[i]):0;
   if(mode==1 && length>h){w[h]=j%2;query[h]=BaseCode::T;} // outside above endpoints
   if(mode==2 && length>h){w[h]=2+j%2;query[h]=BaseCode::A;} // outside below endpoints
   if(mode==3 && length>h){w[h]=j%2?3:0;query[h]=BaseCode::C;} // inside endpoint range
   if(mode>=4 && length>h){const auto mismatch=h+rng()%(length-h);w[mismatch]=rng()%6;}
   if(mode==5 && j==n/2)for(unsigned i=2;i<length;++i)w[i]=static_cast<unsigned>(query[i]);
   if(mode==6 && j%2==0)w.resize(std::max(h,unsigned(length/2))); // padding mismatch
   if(mode==7 && length>h)w[h]=4; // N predecessor/terminator behavior
   if(mode==8 && length>h)query[h+(length-h)/2]=BaseCode::N;
   if(mode==9 && length>h)query.back()=static_cast<BaseCode>(255);
  }
  auto f=make(std::move(words));run(f,query,h,mode<3);++cases;
 }
 auto too_many=make(std::vector<std::vector<std::uint8_t>>(65,{0,1,0}));bool rejected=false;
 try{solveFmdSa(too_many.sa,too_many.genome,std::vector<BaseCode>{BaseCode::A,BaseCode::C},too_many.domain,2);}catch(const std::invalid_argument&){rejected=true;}
 check(rejected,"n>64 entered helper cache");
 std::cout<<cases<<" helper domains: exact longest/all prefixes, stride0, 64-rank cache, endpoints, long queries; n>64 rejected\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
