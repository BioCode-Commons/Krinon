#pragma once

#include "umi.hpp"
#include <string_view>

namespace krinon::star2711b::solo {

struct Selection {
    std::vector<std::uint64_t> totals;
    std::vector<unsigned char> keep;
};
Selection selectCells(std::span<const Column>,std::size_t features,const CellFilter&);
void filterMatrix(const std::filesystem::path& input,const std::string& output,const SoloOptions&);

} // namespace krinon::star2711b::solo
