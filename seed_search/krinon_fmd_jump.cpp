#include "krinon_fmd_jump.hpp"
#include <cstring>
#include <stdexcept>
namespace krinon::star2711b {
namespace {
template<bool Profile> SuffixInterval solve(std::span<const std::uint8_t> keys,const PackedSuffixArray& sa,
    std::span<const std::uint8_t> text,SuffixInterval domain,unsigned k,
    std::span<const BaseCode,8> tail,FmdJumpStatistics* stats,unsigned direction) {
    std::uint16_t code=0;unsigned cert=8;
    for(auto base:tail)code=(code<<2)|static_cast<unsigned>(base);
    while(cert && tail[cert-1]==BaseCode::T)--cert;
    if constexpr(Profile)++stats->certificates[cert];
    auto key=[&](std::uint64_t rank){
        if constexpr(Profile)++stats->key_probes[direction];
        const auto* p=keys.data()+rank*2;
        return unsigned(p[0])|(unsigned(p[1])<<8);
    };
    auto low=domain.begin,high=domain.end;
    while(low<high){const auto mid=low+(high-low)/2;if(key(mid)<code)low=mid+1;else high=mid;}
    const auto begin=low;high=domain.end;
    while(low<high){const auto mid=low+(high-low)/2;if(key(mid)<=code)low=mid+1;else high=mid;}
    const auto end=low;
    if(begin==end)return {};
    // Equal saturated keys certify every character through the last non-T.
    // N/padding has greater true alphabet order than T, so any collisions are
    // after all true matches in this equal-key domain. No lower correction.
    if(cert==8)return {begin,end};
    auto matches=[&](std::uint64_t rank){
        if constexpr(Profile)++stats->sa_probes[direction];
        const auto position=sa[rank];
        for(unsigned i=cert;i<8;++i){
            if(position>text.size() || k+i>=text.size()-position)return false;
            if constexpr(Profile)++stats->characters[direction];
            if(text[position+k+i]!=static_cast<unsigned>(tail[i]))return false;
        }
        return true;
    };
    if(matches(end-1))return {begin,end};
    if constexpr(Profile)++stats->corrections;
    low=begin;high=end-1;
    while(low<high){if constexpr(Profile)++stats->boundary_steps;
        const auto mid=low+(high-low)/2;if(matches(mid))low=mid+1;else high=mid;}
    return low==begin ? SuffixInterval{} : SuffixInterval{begin,low};
}
}
SuffixInterval exactFmdJump(std::span<const std::uint8_t> keys,const PackedSuffixArray& sa,
    std::span<const std::uint8_t> text,SuffixInterval domain,unsigned k,
    std::span<const BaseCode,8> tail,FmdJumpStatistics* stats,unsigned direction) {
    if(domain.begin>domain.end || domain.end>sa.size() || sa.size()>keys.size()/2 || direction>1)
        throw std::invalid_argument("invalid FMD jump key domain");
    for(auto base:tail)if(static_cast<unsigned>(base)>=4)throw std::invalid_argument("FMD jump requires canonical tail");
    return stats ? solve<true>(keys,sa,text,domain,k,tail,stats,direction)
                 : solve<false>(keys,sa,text,domain,k,tail,nullptr,direction);
}
}
