#pragma once

#include "config.hpp"
#include <memory>
#include <span>
#include <unordered_map>

namespace krinon::star2711b::solo {

struct Molecule {
    std::uint32_t gene, umi, reads;
};
struct Entry {
    std::uint32_t gene, count;
};
// Only cells with multigene evidence need these arrays. Rows are sorted,
// each with one weight for each distribution and deduplication mode.
struct WeightedCounts {
    std::size_t reads=0;
    std::vector<std::uint32_t> genes;
    std::vector<double> weights;
};
struct Column {
    std::uint64_t cell;
    std::uint64_t reads=0, total=0;
    std::vector<Entry> entries;
    std::vector<std::uint32_t> other;
    std::unique_ptr<WeightedCounts> weighted;
};

// The key concatenates gene ID and uncorrected UMI.
using UmiCorrections=std::unordered_map<std::uint64_t,std::uint32_t>;

Column countMolecules(std::uint64_t cell,std::vector<Molecule>& molecules,const SoloOptions&,
                      UmiCorrections* changes=nullptr,std::vector<std::uint32_t>* excluded=nullptr);

} // namespace krinon::star2711b::solo
