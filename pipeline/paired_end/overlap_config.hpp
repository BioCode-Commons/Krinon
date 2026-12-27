#pragma once

#include <cstdint>
#include "../../common/types.hpp"

namespace krinon::star2711b {

struct OverlapConfig {
    std::uint64_t peOverlapNbasesMin = 0; // Positive values enable merging.
    double peOverlapMMp = 0.01;
};

} // namespace krinon::star2711b
