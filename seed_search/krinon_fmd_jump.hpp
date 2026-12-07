#pragma once
#include "krinon_fmd_sa.hpp"
namespace krinon::star2711b {
struct FmdJumpStatistics {
    std::uint64_t attempts=0,successes=0,fallbacks=0,forward_singletons=0,wide_singletons=0,lazy_reverse=0;
    std::uint64_t key_probes[2]{},sa_probes[2]{},characters[2]{},corrections=0,boundary_steps=0;
    std::uint64_t certificates[9]{};
};
// Saturated-key equal range followed only by a true-match upper boundary.
// bucket is a complete exact k-prefix domain; tail holds 8 canonical codes.
SuffixInterval exactFmdJump(std::span<const std::uint8_t> keys,const PackedSuffixArray&,
    std::span<const std::uint8_t> physical,SuffixInterval bucket,unsigned k,
    std::span<const BaseCode,8> tail,FmdJumpStatistics* statistics=nullptr,unsigned direction=0);
}
