#pragma once

#include "config.hpp"
#include <span>

namespace krinon::star2711b::solo {

struct Molecule {
    std::uint32_t gene, umi, reads;
};
struct Entry {
    std::uint32_t gene, count;
};
struct Column {
    std::uint64_t cell;
    std::uint64_t reads=0, total=0;
    std::vector<Entry> entries;
};

Column countMolecules(std::uint64_t cell,std::vector<Molecule>& molecules,const SoloOptions&);

} // namespace krinon::star2711b::solo
