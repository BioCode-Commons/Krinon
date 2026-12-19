#pragma once

#include "raw.hpp"

namespace krinon::star2711b {

Result<std::unique_ptr<IReadSource>> openAlignmentInput(const InputSpec&);

} // namespace krinon::star2711b
