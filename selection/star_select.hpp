#pragma once

#include "interface.hpp"

namespace krinon::star2711b {

std::shared_ptr<const IAlignmentSelector> makeStarAlignmentSelector();

} // namespace krinon::star2711b

namespace krinon::star2711b { bool isStarAlignmentSelector(const IAlignmentSelector&) noexcept; }
