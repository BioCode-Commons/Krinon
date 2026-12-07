#include "krinon_fmd_hybrid.hpp"
#include <stdexcept>
namespace krinon::star2711b::detail {
namespace {
std::uint64_t mix(std::uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
}
FmdProbeTrace::FmdProbeTrace():sampling_key(mix(fmdProbeFragment)^mix(++fmdProbeCall)){}
void FmdProbeTrace::observe(std::uint64_t n,std::uint64_t h,std::uint64_t stagnant,std::uint64_t pairs,
    const PackedSuffixArray& sa,std::span<const std::uint8_t> genome,std::span<const BaseCode> query,
    SuffixInterval domain,std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride){
    auto& stats=*fmdHybridStatistics;const auto remaining=query.size()-h;
    const auto rb=remaining<8?0:remaining<16?1:remaining<32?2:remaining<64?3:remaining<128?4:5;
    const auto sb=stagnant==0?0:stagnant==1?1:stagnant<4?2:stagnant<8?3:4;
    ++stats.rank_strata[(fmdCountBin(n)*6+rb)*5+sb];
    const auto group=fmdCandidate(n,remaining,stagnant);if(group<0)return;
    auto& o=opportunity[group];if(o.seen)return;o.seen=true;o.rank_start=pairs;o.h=h;
    auto& c=stats.candidates[group];++c.opportunities;
    if((mix(sampling_key^std::uint64_t(group))&63)==0){o.shadow=true;++c.shadow_calls;
        o.prefixes.assign(prefixes.begin(),prefixes.end());
        o.result=solveFmdSa(sa,genome,query,domain,h,o.prefixes,stride,&c.helper);
    }
}
void FmdProbeTrace::finish(FmdSaResult result,std::span<const BaseCode> query,
    std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride,std::uint64_t pairs){
    for(unsigned group=0;group<3;++group){const auto& o=opportunity[group];if(!o.seen)continue;
        auto& c=fmdHybridStatistics->candidates[group];const auto tail=pairs-o.rank_start;
        c.rank_tail+=tail;++c.rank_tail_bins[fmdLengthBin(tail)];c.next_step_failure+=result.length==o.h;
        ++c.final_length_count[fmdLengthBin(result.length-o.h)*8+fmdCountBin(result.suffixes.end-result.suffixes.begin)];
        if(!o.shadow)continue;c.shadow_rank_tail+=tail;
        bool same=result.length==o.result.length && result.suffixes.begin==o.result.suffixes.begin && result.suffixes.end==o.result.suffixes.end;
        for(std::size_t i=0;i<prefixes.size();++i)if(query.size()-i*stride>=o.h && prefixes[i].length!=UINT64_MAX){
            const auto& p=prefixes[i];const auto& expected=o.prefixes[i];same&=p.length==expected.length && p.begin==expected.begin && p.end==expected.end;}
        if(!same){++c.shadow_mismatches;throw std::runtime_error("terminal FMD SA shadow differs from pure rank result");}
    }
}
} // namespace krinon::star2711b::detail
