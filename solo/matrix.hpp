#pragma once

#include "barcode.hpp"
#include "umi.hpp"
#include "../quantification/gene_counts.hpp"

namespace krinon::star2711b::solo {

enum FeatureStatus { Unmapped, Missing, Ambiguous, AmbiguousMulti, Unresolved, Unsupported,
                     Matched, ExactMatch, Unique, Cells, Umis, FeatureCount };
using BarcodeStats=std::array<std::uint64_t,StatusCount>;
using FeatureStats=std::array<std::uint64_t,FeatureCount>;

struct FeatureRows {
    std::span<const GeneInfo> genes;
    std::string_view junction_table{};
    std::size_t junction_count=0;
    std::size_t size() const { return genes.size()+junction_count; }
};

struct QualityStats {
    std::uint64_t barcode_q30=0, barcode_bases=0, rna_q30=0, rna_total=0;
};

void writeBarcodeStats(const std::filesystem::path&,const BarcodeStats&);
struct VelocityColumn;
void writeVelocity(const std::filesystem::path&,const SoloOptions&,const Barcodes&,std::span<const GeneInfo>,
                   std::vector<VelocityColumn>&,std::span<const std::uint64_t>,
                   const BarcodeStats&,const QualityStats&,const StatsDelta&);
void writeFeature(const std::filesystem::path&,std::string_view name,const SoloOptions&,
                  const Barcodes&,FeatureRows,std::vector<Column>&,
                  FeatureStats,const BarcodeStats&,const QualityStats&,const StatsDelta&,
                  std::vector<std::uint64_t>* kept=nullptr);

} // namespace krinon::star2711b::solo
