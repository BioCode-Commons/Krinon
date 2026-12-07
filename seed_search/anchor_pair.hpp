#pragma once
#include "anchor_unique.hpp"
namespace krinon::star2711b {
// Full RC query certificate; requires the same physical full locus in opposite direction.
bool anchorPairProjection(const GenomeReferenceData&,const AnchorUniqueHit&,std::uint64_t reverse_physical,std::uint64_t Q) noexcept;
Status findAnchorPair(const ISeedFinder&,const MappingRead&,StageWorkspace&,SeedBatch&,AnchorUniqueProbe&);
}
