#pragma once

#include "../common/novel_junctions.hpp"
#include <memory>

#include <array>
#include <cstdint>
#include <string>
#include "../common/types.hpp"
#include "score.hpp"

namespace krinon::star2711b {

struct StitchCommonConfig {
    std::uint64_t alignIntronMin, alignIntronMax;
    std::uint64_t alignSJoverhangMin, alignSJDBoverhangMin;
    std::array<std::int32_t, 4> alignSJstitchMismatchNmax;
    std::uint64_t alignSplicedMateMapLmin;
    double alignSplicedMateMapLminOverLmate;
    std::uint64_t alignTranscriptsPerWindowNmax, alignTranscriptsPerReadNmax;
    std::string alignEndsType;
    bool alignSoftClipAtReferenceEnds;
    bool insertion_flush_right;
    std::string outFilterIntronMotifs, outFilterIntronStrands, outSAMstrandField;
    double outFilterMismatchNoverLmax;
    Score outFilterMultimapScoreRange; // Also used while retaining window candidates.
    std::shared_ptr<NovelJunctions> novel;
    bool chimeric=false; // Keep eligible segments up to the per-window capacity.
    // Nonzero only when the caller permits final selection after the
    // multiple-chimera score gate rules out the entire paired read.
    int chimeric_min_drop = 0;
};
struct SingleStitchConfig {
    StitchCommonConfig common;
    std::array<bool, 2> force_end_extension; // [5-prime, 3-prime].
    // Krinon can also bridge two exact matches on the same diagonal.
    // The STAR short-read configuration relies on end extension instead.
    bool join_collinear_seeds = true;
};
struct PairedStitchConfig {
    StitchCommonConfig common;
    std::array<std::array<bool, 2>, 2> force_end_extension;
    std::uint64_t alignMatesGapMax, protrusion_bases_max;
    bool protrusion_concordant_pair;
    // False selects STAR short-read joins within each mate and STAR tie order.
    bool join_collinear_seeds = true;
    // The caller consumes only STAR-selected alignments at the same score
    // range. Weaker candidates may be omitted before selection.
    bool selected_alignments_only = false;
};

} // namespace krinon::star2711b
