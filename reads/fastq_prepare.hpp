#pragma once

#include "model.hpp"
#include "clip.hpp"

namespace krinon::star2711b {

struct FastqPreparation {
    std::uint64_t absolute=10;
    double fraction=1;
    const ReadClipping* clipping=nullptr;
    std::string_view prepare(std::string_view s,unsigned mate,ClipState& state) const {
        if (!clipping) return s;
        state=clipping->mates[mate].trim(s);
        return s.substr(state.total_5p,s.size()-state.total_5p-state.total_3p);
    }
    std::uint64_t forLength(std::uint64_t length) const {
        const auto relative=fraction*length;
        return relative>=absolute ? absolute : static_cast<std::uint64_t>(relative);
    }
};
PreparedSingleRead prepareSingleFastq(std::string header, std::string sequence,
    std::string quality, std::uint64_t ordinal, FastqPreparation limits={});
PreparedReadPair preparePairedFastq(std::string header1, std::string sequence1,
    std::string quality1, std::string header2, std::string sequence2,
    std::string quality2, std::uint64_t ordinal, FastqPreparation limits={});

} // namespace krinon::star2711b
