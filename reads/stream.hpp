#pragma once

#include "raw.hpp"

namespace krinon::star2711b {

bool requiresStream(const InputSpec&);
Result<std::unique_ptr<IReadSource>> openStream(const InputSpec&);

} // namespace krinon::star2711b
