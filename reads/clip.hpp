#pragma once

#include "model.hpp"

#include <array>
#include <string_view>

namespace krinon::star2711b {

struct MateClipping {
    std::array<ClipEndConfig,2> ends{};
    bool cell_ranger=false;
    std::uint64_t low=0,high=0,invalid=0,mask=0;

    void compile();
    ClipState trim(std::string_view) const;
private:
    std::size_t adapter3(std::string_view) const;
};

struct ReadClipping { std::array<MateClipping,2> mates; };

} // namespace krinon::star2711b
