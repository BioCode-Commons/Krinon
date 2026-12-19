#pragma once

#include "model.hpp"

namespace krinon::star2711b {

struct MismatchBudget {
    std::uint64_t absolute=10;
    double fraction=1;
    std::uint64_t forLength(std::uint64_t length) const {
        const auto relative=fraction*length;
        return relative>=absolute ? absolute : static_cast<std::uint64_t>(relative);
    }
};
PreparedSingleRead prepareSingleFastq(std::string header, std::string sequence,
    std::string quality, std::uint64_t ordinal, MismatchBudget limits={});
PreparedReadPair preparePairedFastq(std::string header1, std::string sequence1,
    std::string quality1, std::string header2, std::string sequence2,
    std::string quality2, std::uint64_t ordinal, MismatchBudget limits={});

} // namespace krinon::star2711b
