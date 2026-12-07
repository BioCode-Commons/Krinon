#pragma once
#include "mapping_interface.hpp"
#include "../../seed_search/full_unique.hpp"
#include "../../selection/config.hpp"
namespace krinon::star2711b {
Status makeFullUniqueWindow(const FullUniqueHit &, const GenomeReferenceData &,
                            const WindowConfig &, WindowBatch &);
Result<std::shared_ptr<const ISingleCandidateMapper>>
makeFullUniqueMapper(ReferenceLease, std::shared_ptr<const ISeedFinder>,
                     std::shared_ptr<const IWindowBuilder>, std::shared_ptr<const ISingleStitcher>,
                     const SingleCandidateMappingConfig &, const SelectionConfig &,
                     bool truly_single_end);
} // namespace krinon::star2711b
