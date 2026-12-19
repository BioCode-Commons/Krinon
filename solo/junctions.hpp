#pragma once

#include "matrix.hpp"
#include "partition.hpp"

namespace krinon::star2711b::solo {

// Reads arrive before junction filtering. Store each skipped interval and
// translate it to a matrix row only when the final SJ table is available.
class JunctionCounter {
public:
    explicit JunctionCounter(const ReferenceMetadata&);
    void add(const SoloOptions&,const Match&,const BarcodeRead&,std::span<const SamRecord>,
             bool mapped,bool multi,std::uint64_t position=0);
    void prepare(std::span<const std::byte> table,const Barcodes&,const SoloOptions&);
    void count(std::size_t partition,const Barcodes&,const SoloOptions&,std::vector<Column>&);
    FeatureRows rows() const { return {{},table_,sites_.size()}; }
    FeatureStats stats{};
private:
    struct Hit {
        std::uint64_t cell, start;
        std::uint64_t umi;
        std::uint32_t gap;
    };
    using Site=std::pair<std::uint64_t,std::uint32_t>;
    std::unordered_map<std::string_view,std::uint64_t> chromosomes_;
    std::array<Partition<Hit>,partitionCount> partitions_;
    Partition<Pending<Hit>> unresolved_;
    std::string_view table_;
    std::vector<Site> sites_;
    std::uint32_t row(const Hit&) const;
};

} // namespace krinon::star2711b::solo
