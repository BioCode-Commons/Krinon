#pragma once
#include "full_unique.hpp"
#include "../../seed_search/anchor_pair.hpp"
namespace krinon::star2711b {
Status makeAnchorPairWindow(const AnchorPairHit &, const GenomeReferenceData &,
                            const WindowConfig &, WindowBatch &);
bool anchorPairPostcondition(const AnchorPairHit &, const MappingRead &,
                             const CandidateSet &) noexcept;
Result<std::shared_ptr<const ISingleCandidateMapper>>
makeAnchorPairMapper(ReferenceLease, std::shared_ptr<const ISeedFinder>,
                     std::shared_ptr<const IWindowBuilder>, std::shared_ptr<const ISingleStitcher>,
                     const SingleCandidateMappingConfig &, const SelectionConfig &, bool);
} // namespace krinon::star2711b
