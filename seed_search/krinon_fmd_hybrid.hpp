#pragma once
#include "krinon_fmd_sa.hpp"
#include <array>
namespace krinon::star2711b::detail {
// Candidate definitions are fixed before the one permitted profiling sample.
inline int fmdCandidate(std::uint64_t n,std::uint64_t remaining,std::uint64_t stagnant) noexcept {
    if(n>=2 && n<=4 && remaining>=16 && stagnant>=2)return 0;
    if(n>=5 && n<=16 && remaining>=16 && stagnant>=4)return 1;
    if(n>=17 && n<=64 && remaining>=32 && stagnant>=8)return 2;
    return -1;
}
// Only this mask may be frozen after the single candidate diagnostic. No grid.
inline constexpr unsigned fmdHybridSelectedGroups=7;
inline unsigned fmdCountBin(std::uint64_t n) noexcept {
    return n<=1?0:n==2?1:n<=4?2:n<=8?3:n<=16?4:n<=32?5:n<=64?6:7;
}
inline unsigned fmdLengthBin(std::uint64_t n) noexcept {
    unsigned bin=0;while(n && bin<7){++bin;n>>=1;}return bin;
}
struct FmdCandidateStatistics {
    std::uint64_t opportunities=0,rank_tail=0,next_step_failure=0,shadow_calls=0,shadow_rank_tail=0,shadow_mismatches=0;
    std::array<std::uint64_t,8> rank_tail_bins{};
    std::array<std::uint64_t,64> final_length_count{};
    FmdSaStatistics helper;
};
struct FmdHybridStatistics {
    std::array<std::uint64_t,240> rank_strata{}; // count(8), remaining(6), stagnant(5)
    std::array<FmdCandidateStatistics,3> candidates;
};
inline thread_local FmdHybridStatistics* fmdHybridStatistics=nullptr;
inline thread_local std::uint64_t fmdProbeFragment=0,fmdProbeCall=0;
// Profiling only. Heap allocation occurs only for deterministic 1/64 shadow
// prefix snapshots, never in the ordinary hybrid or rank search path.
struct FmdProbeTrace {
    struct Opportunity {
        bool seen=false,shadow=false;
        std::uint64_t rank_start=0,h=0;
        FmdSaResult result;
        std::vector<SuffixSeedPrefix> prefixes;
    };
    std::array<Opportunity,3> opportunity;
    std::uint64_t sampling_key=0;
    FmdProbeTrace();
    void observe(std::uint64_t n,std::uint64_t h,std::uint64_t stagnant,std::uint64_t pairs,
        const PackedSuffixArray&,std::span<const std::uint8_t>,std::span<const BaseCode>,SuffixInterval,
        std::span<SuffixSeedPrefix>,std::uint64_t stride);
    void finish(FmdSaResult,std::span<const BaseCode>,std::span<SuffixSeedPrefix>,std::uint64_t stride,std::uint64_t pairs);
};
} // namespace krinon::star2711b::detail
