#pragma once

#include "raw.hpp"

namespace krinon::star2711b {

Result<std::unique_ptr<IReadSource>> openParallelStream(const InputSpec&);

} // namespace krinon::star2711b
