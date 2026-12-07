#pragma once
#include "full_unique.hpp"
namespace krinon::star2711b {
enum class AnchorUniqueReason : unsigned { Unsupported, ReadGuard, NoQuery, Split, Whole, Multiple, Short, Projection, Noncanonical, TooManyMismatch, MismatchBudget, Postcondition, Accepted, PairShort, PairMatch, PairProjection, Count };
const char* anchorUniqueReasonName(AnchorUniqueReason) noexcept;
struct AnchorUniqueHit {
 FullUniqueHit prefix, full;
 std::uint64_t mismatches=0;
};
enum class AnchorUniqueDecision { Decline, Accept };
using AnchorUniqueCallback=Result<AnchorUniqueDecision>(*)(void*,const AnchorUniqueHit&);
// Scalars only; populated by the independent pair search, zero for the old entry.
struct AnchorPairFacts {
 std::uint64_t last_mismatch=0,suffix=0,reverse_length=0,reverse_begin=0,reverse_end=0,reverse_physical=0;
 std::uint64_t reverse_lookup_ns=0;
 unsigned initial_queries[2]{};
 bool prefetched=false,reused=false,unused=false;
 unsigned consumed_by=0; // 0 unused, 1 opposite-prefix preparation, 2 direction1 initial
};
struct AnchorUniqueProbe {
 AnchorPairFacts pair;
 bool profile=false,stop_on_accept=false,accepted=false,attempted=false,cut_reached=false;
 FullUniqueProbe whole;
 AnchorUniqueReason reason=AnchorUniqueReason::Unsupported;
 std::optional<AnchorUniqueHit> hit;
 std::uint64_t length=0,prefix=0,raw_begin=0,raw_end=0;
 std::uint64_t guard_ns=0,callback_ns=0,dispatch_ns=0,remaining_seed_ns=0,delivery_ns=0;
 void* context=nullptr;AnchorUniqueCallback callback=nullptr;
};
// Same physical rank projected twice: exact seed P and complete candidate L.
AnchorUniqueReason projectAnchorUnique(const GenomeReferenceData&,std::uint64_t p,std::uint64_t P,std::uint64_t L,AnchorUniqueHit&) noexcept;
Status findAnchorUnique(const ISeedFinder&,const MappingRead&,StageWorkspace&,SeedBatch&,AnchorUniqueProbe&);
}
