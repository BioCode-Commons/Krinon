#pragma once

#include "interface.hpp"

namespace krinon::star2711b {

Result<std::shared_ptr<const IWindowBuilder>> makeKrinonWindowBuilder(ReferenceLease);

} // namespace krinon::star2711b
