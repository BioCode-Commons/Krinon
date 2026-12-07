#pragma once
#include "full_unique.hpp"
namespace krinon::star2711b {
enum class AnchorPairReason : unsigned {
    Unsupported,
    ReadGuard,
    NoQuery,
    Split,
    Whole,
    Multiple,
    Short,
    Projection,
    Noncanonical,
    TooManyMismatch,
    MismatchBudget,
    Postcondition,
    Accepted,
    PairShort,
    PairMatch,
    PairProjection,
    Count
};
struct AnchorPairHit {
    FullUniqueHit prefix, full;
    std::uint64_t mismatches = 0;
};
enum class AnchorPairDecision { Decline, Accept };
using AnchorPairCallback = Result<AnchorPairDecision> (*)(void *, const AnchorPairHit &);
// The callback borrows only this synchronous call's read and workspace.
struct AnchorPairProbe {
    FullUniqueProbe whole;
    AnchorPairReason reason = AnchorPairReason::Unsupported;
    std::optional<AnchorPairHit> hit;
    bool accepted = false;
    void *context = nullptr;
    AnchorPairCallback callback = nullptr;
};
AnchorPairReason projectContinuousAnchor(const GenomeReferenceData &, std::uint64_t physical,
                                         std::uint64_t prefix_length, std::uint64_t read_length,
                                         AnchorPairHit &) noexcept;
bool anchorPairProjection(const GenomeReferenceData &, const AnchorPairHit &,
                          std::uint64_t reverse_physical, std::uint64_t suffix_length) noexcept;
Status findAnchorPair(const ISeedFinder &, const MappingRead &, StageWorkspace &, SeedBatch &,
                      AnchorPairProbe &);
} // namespace krinon::star2711b
