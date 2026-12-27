#pragma once

#include "interface.hpp"
#include "../reference/view.hpp"

namespace krinon::star2711b {

Result<std::vector<std::byte>> encodeSjTable(const FinalJunctions&,
    const ReferenceMetadata&); // Nine tab-separated columns per row, starting at line one.

} // namespace krinon::star2711b
