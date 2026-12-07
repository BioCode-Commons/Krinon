#pragma once
#include "../../selection/config.hpp"
#include "mapping_interface.hpp"
namespace krinon::star2711b {
// Complete seeding/window construction, followed by an optional strict score certificate.
bool certificateStitchLimitsSupported(const SingleStitchConfig &, const CompatibilityLimits &);
Result<std::shared_ptr<const ISingleCandidateMapper>>
makeAnchorPairMapper(ReferenceLease, std::shared_ptr<const ISeedFinder>,
                     std::shared_ptr<const IWindowBuilder>, std::shared_ptr<const ISingleStitcher>,
                     const SingleCandidateMappingConfig &, const SelectionConfig &,
                     bool truly_single_end);
} // namespace krinon::star2711b
