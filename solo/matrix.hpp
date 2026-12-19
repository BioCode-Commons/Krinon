#pragma once

#include "barcode.hpp"
#include "umi.hpp"
#include "../quantification/gene_counts.hpp"

namespace krinon::star2711b::solo {

enum FeatureStatus { Unmapped, Missing, Ambiguous, AmbiguousMulti, Unresolved, Unsupported,
                     Matched, ExactMatch, Unique, Cells, Umis, FeatureCount };
using BarcodeStats=std::array<std::uint64_t,StatusCount>;
using FeatureStats=std::array<std::uint64_t,FeatureCount>;

struct QualityStats {
    std::uint64_t barcode_q30=0, rna_q30=0, rna_total=0;
};

void writeBarcodeStats(const std::filesystem::path&,const BarcodeStats&);
void writeFeature(const std::filesystem::path&,std::string_view name,const SoloOptions&,
                  const Barcodes&,std::span<const GeneInfo>,std::vector<Column>&,
                  FeatureStats,const BarcodeStats&,const QualityStats&,const StatsDelta&);

} // namespace krinon::star2711b::solo
