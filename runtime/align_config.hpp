#pragma once

#include "defaults.hpp"
#include "../chimeric/config.hpp"
#include "../reads/clip.hpp"
#include "../splice_junction/star_junction.hpp"
#include "../window/config.hpp"

#include <algorithm>
#include <cmath>

namespace krinon::star2711b {

// Resolve parameters once, before a worker starts. The merged read uses the
// first mate's extension settings and the same scoring and retention rules.
struct AlignConfig {
    std::uint32_t random_seed=777;
    bool share_index=false;
    bool original=false;
    chimeric::Config chim;
    SeedConfig seeds=defaultStarSeedConfig();
    PairedStitchConfig stitch=defaultStarPairedStitchConfig();
    ScoreConfig score=defaultStarScoreConfig();
    SelectionConfig selection=defaultStarSelectionConfig();
    ReadFilterConfig filter=defaultStarReadFilterConfig();
    SjOutputConfig sj=defaultStarSjOutputConfig();
    WindowConfig windows{50,16,0,0,9,4,50,10,10000,0,0};

    void startJunctionFilter() {
        if (sj.novel) stitch.common.novel=sj.novel=std::make_shared<NovelJunctions>();
    }
    SingleStitchConfig single() const {
        return {stitch.common,stitch.force_end_extension[0],stitch.join_collinear_seeds};
    }
    WindowConfig window(std::uint32_t chromosome_bits,std::uint64_t genome) const {
        auto w=windows;
        const auto gap=std::max(stitch.common.alignIntronMax,stitch.alignMatesGapMax);
        if (gap) {
            // Genome_genomeLoad.cpp uses integer division before rounding
            // log2 to the nearest bin size. The chromosome limits its width.
            const auto distance=std::max<std::uint64_t>({4,stitch.common.alignIntronMax,
                stitch.alignMatesGapMax ? stitch.alignMatesGapMax : 1000});
            w.winBinNbits=std::lround(std::log2(std::max(distance/4,genome/40000+1)));
        }
        w.winBinNbits=std::min(w.winBinNbits,chromosome_bits);
        w.winBinChrNbits=chromosome_bits-w.winBinNbits;
        w.winBinN=(genome>>w.winBinNbits)+1;
        if (gap) {
            w.winFlankNbins=(gap>>w.winBinNbits)+1;
            w.winAnchorDistNbins=2*w.winFlankNbins;
        }
        return w;
    }
};

} // namespace krinon::star2711b
