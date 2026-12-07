#pragma once
#include "anchor_unique.hpp"
#include "../../seed_search/anchor_pair.hpp"
namespace krinon::star2711b {
Result<std::shared_ptr<const ISingleCandidateMapper>> makeAnchorPairMapper(ReferenceLease,std::shared_ptr<const ISeedFinder>,std::shared_ptr<const IWindowBuilder>,std::shared_ptr<const ISingleStitcher>,const SingleCandidateMappingConfig&,const SelectionConfig&,bool truly_single_end);
}
