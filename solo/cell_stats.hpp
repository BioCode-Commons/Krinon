#pragma once

#include "barcode.hpp"
#include "umi.hpp"
#include "../quantification/gene_counts.hpp"

#include <mutex>

namespace krinon::star2711b::solo {

using ReadFlags=std::array<std::uint16_t,featureNames.size()>;

// Keep per-fragment evidence through delayed barcode correction. Count each requested gene
// feature, including reads assigned to zero genes.
class CellStats {
public:
    explicit CellStats(const SoloOptions& options) : opt_(options) {}
    ReadFlags begin(std::span<const SamRecord>,bool mapped,bool multi,BarcodeStatus) const;
    void annotate(ReadFlags&,std::size_t index,int gene,bool exonic,unsigned priority) const;
    void add(std::uint64_t cell,const ReadFlags&);
    void write(const std::filesystem::path&,std::size_t index,const Barcodes&,
               std::span<const Column> columns) const;
private:
    using Totals=std::array<std::uint64_t,15>;
    struct Bucket {
        std::mutex mutex;
        std::unordered_map<std::uint64_t,std::vector<Totals>> cells;
    };
    const SoloOptions& opt_;
    std::array<Bucket,128> buckets_;
};

} // namespace krinon::star2711b::solo
