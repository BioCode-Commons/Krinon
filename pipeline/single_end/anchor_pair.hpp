#pragma once
#include "../../selection/config.hpp"
#include "mapping_interface.hpp"
namespace krinon::star2711b {
// Certified single-end reductions with complete fallback for ambiguous cases.
Result<std::shared_ptr<const ISingleCandidateMapper>>
makeAnchorPairMapper(ReferenceLease, std::shared_ptr<const ISeedFinder>,
                     std::shared_ptr<const IWindowBuilder>, std::shared_ptr<const ISingleStitcher>,
                     const SingleCandidateMappingConfig &, const SelectionConfig &,
                     bool truly_single_end);
} // namespace krinon::star2711b
