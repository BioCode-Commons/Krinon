#pragma once

#include "interface.hpp"

namespace krinon::star2711b {

Result<std::shared_ptr<const IWindowBuilder>> makeKrinonNativeWindowBuilder(ReferenceLease, bool bitmap);

} // namespace krinon::star2711b
