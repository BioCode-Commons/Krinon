#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace krinon::star2711b {

enum class BarcodeMatch { Exact, Single, Multi, Pseudocount, PseudocountN, EditTwo };
enum class UmiDedup { Exact, None, All, Directional, DirectionalTools, CellRanger };
inline constexpr std::array dedupNames{"Exact","NoDedup","1MM_All","1MM_Directional",
                                      "1MM_Directional_UMItools","1MM_CR"};
enum class Distribution { Uniform, Rescue, PropUnique, EM };
inline constexpr std::array distributionNames{"Uniform","Rescue","PropUnique","EM"};
enum class UmiFilter { None, MultiGene, MultiGeneAll, CellRanger };

struct CellFilter {
    enum Mode { None, Top, Knee, EmptyDrops } mode = Knee;
    unsigned cells = 3000;
    double percentile = 0.99, ratio = 10;
    unsigned empty_begin=45000, empty_end=90000, umi_min=500;
    double min_fraction=0.01;
    unsigned max_candidates=20000;
    double fdr=0.01;
    unsigned simulations=10000;
};

enum class GeneFeature { Gene, Full, ExonFirst, Ex50pAS };
inline constexpr std::array featureNames{"Gene","GeneFull","GeneFull_ExonOverIntron","GeneFull_Ex50pAS"};

struct SoloOptions {
    bool enabled = false;
    bool smart=false, complex=false, read_stats=false;
    unsigned quality_base=33;
    // String barcodes are interned in input order. Labels are read only
    // when materializing matrices and sorted BAM after the workers finish.
    std::shared_ptr<std::vector<std::string>> string_labels;
    std::vector<std::string> mitochondrial{"chrM","M","MT"};
    std::vector<std::filesystem::path> whitelist_parts;
    std::vector<std::string> cb_positions;
    std::string umi_position,adapter;
    unsigned adapter_mismatches=1;
    std::vector<std::string> group_names;
    bool tag_only=false, corrected=false;
    bool junctions=false, velocity=false, gene_first=true, transcript3p=false;
    std::filesystem::path clusters;
    bool gene_tags=false, match_tag=false;
    std::vector<std::string> raw_tags;
    std::vector<std::filesystem::path> files;
    std::filesystem::path whitelist;
    unsigned barcode_mate=0;
    unsigned cb_start=1, cb_len=16, umi_start=17, umi_len=10, read_length=1;
    unsigned strand=1; // unstranded, forward, reverse
    std::vector<GeneFeature> features{GeneFeature::Gene};
    bool has(GeneFeature f) const { return std::find(features.begin(),features.end(),f)!=features.end(); }
    bool needsSpans() const { return has(GeneFeature::Full) || has(GeneFeature::ExonFirst); }
    BarcodeMatch match=BarcodeMatch::Multi;
    UmiDedup dedup=UmiDedup::All;
    std::vector<UmiDedup> dedup_modes;
    std::vector<Distribution> distributions;
    UmiFilter filtering=UmiFilter::None;
    CellFilter cells;
    std::array<std::string,4> names{"Solo.out/","features.tsv","barcodes.tsv","matrix.mtx"};
    std::string field3="Gene Expression";
};

} // namespace krinon::star2711b
