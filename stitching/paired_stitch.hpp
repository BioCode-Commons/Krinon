#pragma once

#include "paired_interface.hpp"

namespace krinon::star2711b {

Result<std::shared_ptr<const IPairedStitcher>> makeStarPairedStitcher(
    ReferenceLease reference);

} // namespace krinon::star2711b
