#pragma once

#include "model.hpp"

namespace krinon::star2711b {

// Accept the four mandatory columns of sjdbFileChrStartEnd as well as
// STAR's nine-column SJ.out.tab, using 1-based inclusive input positions.
void readJunctions(std::vector<JunctionProposal>&, const ReferenceMetadata&,
                   const std::filesystem::path&, std::uint8_t priority);

} // namespace krinon::star2711b
