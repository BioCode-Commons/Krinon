#include "krinon_fmd_forward.hpp"
#include <algorithm>
#include <stdexcept>
namespace krinon::star2711b {
namespace {
template<bool Profile> FmdForwardKeyResult lookup(std::span<const std::uint8_t> keys,const PackedSuffixArray& sa,
    std::span<const std::uint8_t> text,SuffixInterval domain,unsigned k,std::span<const BaseCode,8> tail,
    unsigned m,FmdForwardStatistics* stats,unsigned direction) {
    if constexpr(Profile)if(m<8)++stats->short_key_intervals;
    if(!m)return {domain.begin==domain.end ? FmdForwardKeyKind::Absent : FmdForwardKeyKind::Exact,domain,domain.begin};
    std::uint32_t code=0;for(unsigned i=0;i<m;++i)code=code*4+static_cast<unsigned>(tail[i]);
    const auto shift=2*(8-m);const std::uint32_t lower=code<<shift,upper=(code+1)<<shift;
    auto key=[&](std::uint64_t rank){if constexpr(Profile)++stats->key_probes[direction];
        const auto* p=keys.data()+2*rank;return std::uint32_t(p[0])|(std::uint32_t(p[1])<<8);};
    auto lo=domain.begin,hi=domain.end;std::uint32_t witness=0;bool valid=false;
    while(lo<hi){const auto mid=lo+(hi-lo)/2;const auto value=key(mid);
        if(value<lower)lo=mid+1;else {hi=mid;witness=value;valid=true;}}
    const auto begin=lo;
    // The last high endpoint is a witnessed first key >= lower. 0xffff is data.
    if(begin==domain.end || !valid || witness>=upper){
        if constexpr(Profile)++stats->raw_absent[direction];
        return {FmdForwardKeyKind::Absent,{},begin};
    }
    std::uint64_t end=begin+1;
    if(end<domain.end && key(end)<upper){
        if constexpr(Profile)++stats->raw_multiple[direction];
        lo=end+1;hi=domain.end;
        while(lo<hi){const auto mid=lo+(hi-lo)/2;if(key(mid)<upper)lo=mid+1;else hi=mid;}
        end=lo;
    }else if constexpr(Profile)++stats->raw_singletons[direction];
    auto cert=m;while(cert && tail[cert-1]==BaseCode::T)--cert;
    if constexpr(Profile)++stats->certificates[cert];
    if(cert==m)return {FmdForwardKeyKind::Exact,{begin,end},begin};
    auto match=[&](std::uint64_t rank){if constexpr(Profile)++stats->validation_sa_probes[direction];
        const auto position=sa[rank];
        for(unsigned i=cert;i<m;++i){
            if(position>text.size() || k+i>=text.size()-position)return false;
            if constexpr(Profile)++stats->validation_characters[direction];
            if(text[position+k+i]!=static_cast<unsigned>(tail[i]))return false;
        }
        return true;
    };
    if(match(end-1))return {FmdForwardKeyKind::Exact,{begin,end},begin};
    if constexpr(Profile)++stats->corrections;
    lo=begin;hi=end-1;
    while(lo<hi){if constexpr(Profile)++stats->boundary_steps;
        const auto mid=lo+(hi-lo)/2;if(match(mid))lo=mid+1;else hi=mid;}
    return lo==begin ? FmdForwardKeyResult{FmdForwardKeyKind::FilteredEmpty,{},begin}
                    : FmdForwardKeyResult{FmdForwardKeyKind::Exact,{begin,lo},begin};
}
void check(std::span<const std::uint8_t> keys,const PackedSuffixArray& sa,SuffixInterval domain,
    std::span<const BaseCode,8> tail,unsigned m,unsigned direction){
    if(domain.begin>domain.end || domain.end>sa.size() || sa.size()>keys.size()/2 || m>8 || direction>1)
        throw std::invalid_argument("invalid forward key domain");
    for(unsigned i=0;i<m;++i)if(static_cast<unsigned>(tail[i])>=4)throw std::invalid_argument("forward key requires canonical prefix");
}
template<bool Profile> FmdSaResult absent(std::span<const std::uint8_t> keys,const PackedSuffixArray& sa,
    std::span<const std::uint8_t> text,std::span<const BaseCode> query,SuffixInterval domain,unsigned k,
    std::uint64_t insertion,std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride,FmdForwardStatistics* stats){
    std::uint64_t longest=k;
    auto probe=[&](std::uint64_t rank){if constexpr(Profile)++stats->neighbor_sa_probes;
        const auto position=sa[rank];std::uint64_t length=k;
        while(length<k+8 && position<=text.size() && length<text.size()-position){
            if constexpr(Profile)++stats->neighbor_characters;
            if(text[position+length]!=static_cast<unsigned>(query[length]))break;
            ++length;
        }
        longest=std::max(longest,length);
    };
    if(insertion>domain.begin)probe(insertion-1);
    if(insertion<domain.end)probe(insertion);
    if(longest>=k+8)throw std::logic_error("raw-absent key had full wide match");
    const auto tail=std::span<const BaseCode,8>(query.data()+k,8);
    // Only eight possible lengths k..k+7, never a read-length trace in Match.
    std::array<SuffixInterval,8> cache;unsigned ready=1;cache[0]=domain;
    auto interval=[&](unsigned m){
        if(!(ready&(1u<<m))){const auto result=lookup<Profile>(keys,sa,text,domain,k,tail,m,stats,0);
            if(result.kind!=FmdForwardKeyKind::Exact)throw std::logic_error("neighbor-proven prefix missing complete key domain");
            cache[m]=result.suffixes;ready|=1u<<m;}
        return cache[m];
    };
    const auto found=interval(longest-k);
    for(std::size_t i=0;i<prefixes.size();++i){const auto r=query.size()-i*stride;
        if(r>longest)prefixes[i]={};
        else if(r>=k){const auto d=interval(r-k);prefixes[i]={r,d.begin,d.end};}
    }
    return {longest,found};
}
}
FmdForwardKeyResult exactFmdForwardKey(std::span<const std::uint8_t> keys,const PackedSuffixArray& sa,
    std::span<const std::uint8_t> text,SuffixInterval domain,unsigned k,std::span<const BaseCode,8> tail,
    unsigned m,FmdForwardStatistics* stats,unsigned direction){
    check(keys,sa,domain,tail,m,direction);
    return stats ? lookup<true>(keys,sa,text,domain,k,tail,m,stats,direction)
                 : lookup<false>(keys,sa,text,domain,k,tail,m,nullptr,direction);
}
FmdSaResult finishFmdForwardAbsent(std::span<const std::uint8_t> keys,const PackedSuffixArray& sa,
    std::span<const std::uint8_t> text,std::span<const BaseCode> query,SuffixInterval domain,unsigned k,
    std::uint64_t insertion,std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride,FmdForwardStatistics* stats){
    if(query.size()<std::uint64_t(k)+8 || insertion<domain.begin || insertion>domain.end || domain.begin==domain.end)
        throw std::invalid_argument("invalid absent forward domain");
    check(keys,sa,domain,std::span<const BaseCode,8>(query.data()+k,8),8,0);
    if(prefixes.size()>1 && stride>query.size()/(prefixes.size()-1))throw std::invalid_argument("forward prefix stride exceeds query");
    return stats ? absent<true>(keys,sa,text,query,domain,k,insertion,prefixes,stride,stats)
                 : absent<false>(keys,sa,text,query,domain,k,insertion,prefixes,stride,nullptr);
}
}
