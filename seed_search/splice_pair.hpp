#pragma once
#include "anchor_pair.hpp"
#include "../window/config.hpp"
#include "../stitching/config.hpp"
namespace krinon::star2711b {
enum class SplicePairReason:unsigned { Unsupported, ReadGuard, OldAccept, Split, Whole, Multiple, Short, Projection, ReverseMatch, Coverage, Direction, Geometry, Window, Postcondition, Accepted, Count };
const char* splicePairReasonName(SplicePairReason) noexcept;
struct SplicePairHit {
 FullUniqueHit prefix,reverse;
 std::uint64_t length=0,intron=0;
 // Genome-ascending order; read offsets are in the window orientation.
 const FullUniqueHit& left()const noexcept{return orientation==Orientation::Forward?prefix:reverse;}
 const FullUniqueHit& right()const noexcept{return orientation==Orientation::Forward?reverse:prefix;}
 std::uint64_t right_read_start=0;
 Orientation orientation{};
};
using SplicePairCallback=Result<AnchorUniqueDecision>(*)(void*,const SplicePairHit&);
struct SplicePairLimits {
 std::uint64_t intron_min=0,intron_max=0,bin_count=0,anchor_distance=0;
 std::uint32_t bin_bits=0,chromosome_bin_bits=0;
};
inline SplicePairLimits splicePairLimits(const WindowConfig& w,const StitchCommonConfig& s)noexcept{return {s.alignIntronMin,s.alignIntronMax,w.winBinN,w.winAnchorDistNbins,w.winBinNbits,w.winBinChrNbits};}
struct SplicePairProbe {
 AnchorUniqueProbe old;
 SplicePairLimits limits;
 bool stop_on_accept=true,attempted=false,accepted=false,cut_reached=false;
 bool extra_reverse=false,reused=false,unused=false,timing_valid=true;
 unsigned consumed_by=0;
 SplicePairReason reason=SplicePairReason::ReadGuard;
 std::optional<SplicePairHit> hit;
 std::uint64_t prefix_physical=0,reverse_length=0,reverse_begin=0,reverse_end=0,reverse_physical=0;
 std::uint64_t guard_ns=0,reverse_ns=0,callback_ns=0,dispatch_ns=0,remaining_seed_ns=0,delivery_ns=0;
 void* context=nullptr;SplicePairCallback callback=nullptr;
};
SplicePairReason projectSplicePair(const GenomeReferenceData&,std::uint64_t p,std::uint64_t P,std::uint64_t q,std::uint64_t Q,std::uint64_t L,const SplicePairLimits&,SplicePairHit&) noexcept;
inline SplicePairReason projectSplicePair(const GenomeReferenceData& r,std::uint64_t p,std::uint64_t P,std::uint64_t q,std::uint64_t Q,std::uint64_t L,const WindowConfig& w,const StitchCommonConfig& s,SplicePairHit& h) noexcept{return projectSplicePair(r,p,P,q,Q,L,splicePairLimits(w,s),h);}
Status findSplicePair(const ISeedFinder&,const MappingRead&,StageWorkspace&,SeedBatch&,SplicePairProbe&);
}
