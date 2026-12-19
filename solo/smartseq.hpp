#pragma once

#include "partition.hpp"
#include "umi.hpp"
#include "../sam/model.hpp"

namespace krinon::star2711b::solo {

// Extend each end through its soft clipping in the oriented fragment.
// A file group identifies a cell. Equal spans within that cell and feature
// count as a single molecule when Exact is requested.
std::uint64_t extendedSpan(std::span<const SamRecord> hit,const SmartRead&,bool projected);
struct PositionHit {
    std::uint64_t span;
    std::uint32_t cell, feature;
};
void countPositions(std::vector<PositionHit>&,const SoloOptions&,std::vector<Column>&);

class SmartSeq {
    std::array<std::array<Partition<PositionHit>,partitionCount>,featureNames.size()> groups_;
public:
    void add(std::size_t feature,PositionHit hit);
    void count(std::size_t feature,std::size_t partition,const SoloOptions&,std::vector<Column>&);
};

} // namespace krinon::star2711b::solo
