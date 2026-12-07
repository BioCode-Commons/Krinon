#pragma once
#include "krinon_fmd_sa.hpp"
namespace krinon::star2711b {
enum class FmdForwardKeyKind { Absent, FilteredEmpty, Exact };
struct FmdForwardKeyResult { FmdForwardKeyKind kind; SuffixInterval suffixes; std::uint64_t insertion; };
struct FmdForwardStatistics {
    std::uint64_t attempts=0,raw_absent_terminations=0,collision_empty_fallbacks=0,exact_wide=0;
    std::uint64_t forward_singletons=0,wide_singletons=0,immediate_sa=0,lazy_reverse=0;
    std::uint64_t key_probes[2]{},raw_absent[2]{},raw_singletons[2]{},raw_multiple[2]{};
    std::uint64_t validation_sa_probes[2]{},validation_characters[2]{};
    std::uint64_t neighbor_sa_probes=0,neighbor_characters=0,short_key_intervals=0,corrections=0,boundary_steps=0;
    std::uint64_t certificates[9]{};
};
// prefix_bases 0..8; 32-bit range endpoints preserve the exclusive 65536 bound.
FmdForwardKeyResult exactFmdForwardKey(std::span<const std::uint8_t> keys,const PackedSuffixArray&,
    std::span<const std::uint8_t> physical,SuffixInterval complete_k_domain,unsigned k,
    std::span<const BaseCode,8> tail,unsigned prefix_bases=8,FmdForwardStatistics* stats=nullptr,unsigned direction=0);
// Requires raw-absent insertion point for the full canonical k+8 query prefix.
// Reconstructs every requested exact domain from the original complete k domain.
FmdSaResult finishFmdForwardAbsent(std::span<const std::uint8_t> keys,const PackedSuffixArray&,
    std::span<const std::uint8_t> physical,std::span<const BaseCode> query,SuffixInterval complete_k_domain,
    unsigned k,std::uint64_t insertion,std::span<SuffixSeedPrefix> prefixes={},std::uint64_t stride=0,
    FmdForwardStatistics* stats=nullptr);
}
