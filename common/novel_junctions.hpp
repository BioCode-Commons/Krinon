#pragma once

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

namespace krinon::star2711b {

// The scheduler publishes the sorted list between worker groups. Coordinates
// use half-open introns in the reference, before SAM strand conversion.
struct NovelJunctions {
    bool ready=false;
    std::vector<std::pair<std::uint64_t,std::uint64_t>> introns;
    bool allows(std::uint64_t start,std::uint64_t end) const {
        return !ready || std::binary_search(introns.begin(),introns.end(),std::pair{start,end});
    }
};

} // namespace krinon::star2711b
