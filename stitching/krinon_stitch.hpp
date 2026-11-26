#pragma once

#include "single_interface.hpp"
#include "paired_interface.hpp"

namespace krinon::star2711b {

Result<std::shared_ptr<const ISingleStitcher>> makeKrinonSingleStitcher(ReferenceLease);
Result<std::shared_ptr<const IPairedStitcher>> makeKrinonPairedStitcher(ReferenceLease);

} // namespace krinon::star2711b
