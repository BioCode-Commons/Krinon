#include "krinon_fmd_sa.hpp"
#include <algorithm>
#include <stdexcept>
namespace krinon::star2711b {
namespace {
struct Cache {
    std::uint64_t lcp[64]; // Only read when the corresponding visited bit is set.
    std::uint64_t visited=0,less=0;
};
static_assert(sizeof(Cache)==528);
template<bool Profile> FmdSaResult solve(const PackedSuffixArray& sa,
    std::span<const std::uint8_t> genome,std::span<const BaseCode> query,
    SuffixInterval domain,std::uint64_t h,std::span<SuffixSeedPrefix> prefixes,
    std::uint64_t stride,FmdSaStatistics* stats) {
    std::uint64_t end=0;while(end<query.size() && static_cast<unsigned>(query[end])<4)++end;
    const auto n=domain.end-domain.begin;
    if(domain.end<domain.begin || !n || n>64 || domain.end>sa.size() || h>end ||
       (prefixes.size()>1 && stride>query.size()/(prefixes.size()-1)))
        throw std::invalid_argument("invalid terminal FMD SA domain/prefix schedule");
    Cache cache;
    if constexpr(Profile)++stats->calls;
    auto probe=[&](std::uint64_t i){const auto bit=1ULL<<i;
        if(!(cache.visited&bit)){
            const auto position=sa[domain.begin+i];
            if(position>genome.size() || h>genome.size()-position)throw std::out_of_range("FMD SA physical proof out of bounds");
            auto matched=h;bool less=false;
            while(matched<end && matched<genome.size()-position){
                const auto reference=genome[position+matched];
                if constexpr(Profile)++stats->characters;
                if(reference!=static_cast<unsigned>(query[matched])){less=reference<static_cast<unsigned>(query[matched]);break;}
                ++matched;
            }
            cache.lcp[i]=matched;cache.visited|=bit;if(less)cache.less|=bit;
            if constexpr(Profile)++stats->probes;
        }else if constexpr(Profile)++stats->cache_hits;
        return cache.lcp[i];
    };
    auto bound=[&](std::uint64_t length,bool upper,std::uint64_t lo,std::uint64_t hi){
        while(lo<hi){const auto middle=lo+(hi-lo)/2;const auto matched=probe(middle);
            if constexpr(Profile)++stats->boundary_steps;
            const bool below=matched<length && (cache.less&(1ULL<<middle));
            if(below || (upper && matched>=length))lo=middle+1;else hi=middle;
        }return lo;
    };
    const auto first=probe(0),last=probe(n-1),common=std::min(first,last);
    std::uint64_t length=0,begin=0,finish=n;
    if(first==end && last==end){length=end;if constexpr(Profile)++stats->endpoint_full;}
    else if(first==last && bool(cache.less&1)==bool(cache.less&(1ULL<<(n-1)))){
        // Equal mismatch depth and equal ordering sign: the query character is
        // outside the sorted endpoint range. Every suffix has exactly this LCP.
        length=first;if constexpr(Profile)++stats->endpoint_outside;
    }else{
        const auto insertion=bound(end,false,0,n);
        std::uint64_t best=0;
        if(insertion<n){best=insertion;length=probe(insertion);}
        if(insertion && probe(insertion-1)>length){best=insertion-1;length=probe(best);}
        if(length>common){begin=bound(length,false,0,best);finish=bound(length,true,best+1,n);}
    }
    const FmdSaResult result{length,{domain.begin+begin,domain.begin+finish}};
    // Requested lengths descend. The already solved interval is nested inside
    // each next one: search only outside its known matching interior.
    auto previous_length=length,previous_begin=begin,previous_end=finish;
    for(std::size_t i=0;i<prefixes.size();++i){const auto requested=query.size()-i*stride;
        if(requested<h)continue;
        if(requested>length){prefixes[i]={};continue;}
        if(requested<=common){previous_begin=0;previous_end=n;}
        else if(requested!=previous_length){previous_begin=bound(requested,false,0,previous_begin);
            previous_end=bound(requested,true,previous_end,n);}
        prefixes[i]={requested,domain.begin+previous_begin,domain.begin+previous_end};previous_length=requested;
    }
    if constexpr(Profile)stats->visited=cache.visited;
    return result;
}
}
FmdSaResult solveFmdSa(const PackedSuffixArray& sa,std::span<const std::uint8_t> genome,
    std::span<const BaseCode> query,SuffixInterval domain,std::uint64_t h,
    std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride,FmdSaStatistics* stats) {
    return stats ? solve<true>(sa,genome,query,domain,h,prefixes,stride,stats) :
                   solve<false>(sa,genome,query,domain,h,prefixes,stride,nullptr);
}
} // namespace krinon::star2711b
