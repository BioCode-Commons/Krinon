#pragma once

#include <cstdint>
#include "types.hpp"

namespace krinon::star2711b {

struct CompatibilityLimits {
    std::uint64_t max_combined_read_length; // DEF_readSeqLengthMax applies to the combined read.
    std::uint64_t max_name_length, max_blocks, max_multimaps;
    std::uint32_t max_sj_repeat_search;
};

} // namespace krinon::star2711b
