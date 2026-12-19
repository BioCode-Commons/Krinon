#include "align_options.hpp"

#include <charconv>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace krinon::star2711b {

bool parseAlignOption(AlignConfig& cfg,std::string_view flag,int argc,char** argv,int& i) {
    auto& s=cfg.stitch.common;
    auto& j=cfg.sj;
    const auto more=[&] { return i<argc && !std::string_view(argv[i]).starts_with("--"); };
    const auto invalid=[&] { throw std::invalid_argument("invalid value for "+std::string(flag)); };
    const auto next=[&]() -> std::string_view {
        if (!more()) invalid();
        return argv[i++];
    };
    const auto choice=[&](std::initializer_list<std::string_view> choices) {
        const auto word=next();
        if (std::find(choices.begin(),choices.end(),word)==choices.end()) invalid();
        return word;
    };
    const auto number=[&]<class T>(T& n,bool positive=false) {
        const auto word=next();
        const auto end=word.data()+word.size();
        const auto result=std::from_chars(word.data(),end,n);
        if (result.ec!=std::errc{} || result.ptr!=end || (positive && n<=0)) invalid();
        if constexpr (std::is_unsigned_v<T>) {
            if (n>UINT32_MAX) invalid();
        } else if constexpr (std::is_floating_point_v<T>) {
            if (!std::isfinite(n) || (n<0 && flag!="--scoreGenomicLengthLog2scale")) invalid();
        }
    };
    const auto thresholds=[&](auto& values) {
        for (auto& x : values) {
            number(x);
            if (x<0) x=std::numeric_limits<std::int32_t>::max();
        }
    };
    if (flag=="--outFilterType") {
        j.novel=choice({"Normal","BySJout"})=="BySJout" ? std::make_shared<NovelJunctions>() : nullptr;
        s.novel=j.novel;
    }
    else if (flag=="--chimSegmentMin") number(cfg.chim.minimum);
    else if (flag=="--chimJunctionOverhangMin") number(cfg.chim.overhang);
    else if (flag=="--chimScoreMin") number(cfg.chim.score_min);
    else if (flag=="--chimScoreDropMax") number(cfg.chim.drop);
    else if (flag=="--chimScoreSeparation") number(cfg.chim.separation);
    else if (flag=="--chimScoreJunctionNonGTAG") number(cfg.chim.noncanonical);
    else if (flag=="--chimSegmentReadGapMax") number(cfg.chim.read_gap);
    else if (flag=="--chimMainSegmentMultNmax") number(cfg.chim.main_limit);
    else if (flag=="--chimMultimapNmax") number(cfg.chim.multiple);
    else if (flag=="--chimMultimapScoreRange") number(cfg.chim.range);
    else if (flag=="--chimNonchimScoreDropMin") number(cfg.chim.nonchim_drop);
    else if (flag=="--chimOutType") {
        auto& c=cfg.chim;
        c.junctions=c.separate=c.within=false;
        do {
            const auto word=next();
            if (word=="Junctions") c.junctions=true;
            else if (word=="SeparateSAMold") c.separate=true;
            else if (word=="WithinBAM") c.within=true;
            else if (word=="HardClip" || word=="SoftClip") c.hard_clip=word=="HardClip";
            else invalid();
        } while (more());
        if (!c.junctions && !c.within && !c.separate) invalid();
    }
    else if (flag=="--chimFilter") cfg.chim.ban_n=choice({"banGenomicN","None"})=="banGenomicN";
    else if (flag=="--chimOutJunctionFormat") {
        cfg.chim.summary=false;
        do { cfg.chim.summary|=choice({"0","1"})=="1"; } while (more());
    }
    else if (flag=="--seedSearchStartLmax") number(cfg.seeds.seedSearchStartLmax,true);
    else if (flag=="--seedSearchStartLmaxOverLread") number(cfg.seeds.seedSearchStartLmaxOverLread,true);
    else if (flag=="--seedSearchLmax") number(cfg.seeds.seedSearchLmax);
    else if (flag=="--seedMultimapNmax") number(cfg.seeds.seedMultimapNmax,true);
    else if (flag=="--seedPerReadNmax") number(cfg.seeds.seedPerReadNmax,true);
    else if (flag=="--seedSplitMin") number(cfg.seeds.seedSplitMin,true);
    else if (flag=="--seedMapMin") number(cfg.seeds.seedMapMin,true);
    else if (flag=="--winAnchorMultimapNmax") number(cfg.windows.winAnchorMultimapNmax,true);
    else if (flag=="--winAnchorDistNbins") number(cfg.windows.winAnchorDistNbins);
    else if (flag=="--winFlankNbins") number(cfg.windows.winFlankNbins);
    else if (flag=="--seedPerWindowNmax") number(cfg.windows.seedPerWindowNmax,true);
    else if (flag=="--seedNoneLociPerWindow") number(cfg.windows.seedNoneLociPerWindow,true);
    else if (flag=="--alignWindowsPerReadNmax") number(cfg.windows.alignWindowsPerReadNmax,true);
    else if (flag=="--alignMatesGapMax") number(cfg.stitch.alignMatesGapMax);
    else if (flag=="--alignIntronMin") number(s.alignIntronMin,true);
    else if (flag=="--alignIntronMax") number(s.alignIntronMax);
    else if (flag=="--alignSJoverhangMin") number(s.alignSJoverhangMin,true);
    else if (flag=="--alignSJDBoverhangMin") number(s.alignSJDBoverhangMin,true);
    else if (flag=="--alignSplicedMateMapLmin") number(s.alignSplicedMateMapLmin);
    else if (flag=="--alignSplicedMateMapLminOverLmate") number(s.alignSplicedMateMapLminOverLmate);
    else if (flag=="--alignTranscriptsPerWindowNmax") number(s.alignTranscriptsPerWindowNmax,true);
    else if (flag=="--alignTranscriptsPerReadNmax") number(s.alignTranscriptsPerReadNmax,true);
    else if (flag=="--scoreGap") number(cfg.score.scoreGap);
    else if (flag=="--scoreGapNoncan") number(cfg.score.scoreGapNoncan);
    else if (flag=="--scoreGapGCAG") number(cfg.score.scoreGapGCAG);
    else if (flag=="--scoreGapATAC") number(cfg.score.scoreGapATAC);
    else if (flag=="--scoreGenomicLengthLog2scale") number(cfg.score.scoreGenomicLengthLog2scale);
    else if (flag=="--scoreDelOpen") number(cfg.score.scoreDelOpen);
    else if (flag=="--scoreDelBase") number(cfg.score.scoreDelBase);
    else if (flag=="--scoreInsOpen") number(cfg.score.scoreInsOpen);
    else if (flag=="--scoreInsBase") number(cfg.score.scoreInsBase);
    else if (flag=="--scoreStitchSJshift") number(cfg.score.scoreStitchSJshift);
    else if (flag=="--sjdbScore") number(cfg.score.sjdbScore);
    else if (flag=="--outFilterMultimapNmax") number(cfg.selection.outFilterMultimapNmax,true);
    else if (flag=="--outFilterMismatchNmax") number(cfg.filter.outFilterMismatchNmax);
    else if (flag=="--outFilterMismatchNoverReadLmax") number(cfg.filter.outFilterMismatchNoverReadLmax);
    else if (flag=="--outFilterScoreMin") number(cfg.filter.outFilterScoreMin);
    else if (flag=="--outFilterScoreMinOverLread") number(cfg.filter.outFilterScoreMinOverLread);
    else if (flag=="--outFilterMatchNminOverLread") number(cfg.filter.outFilterMatchNminOverLread);
    else if (flag=="--limitOutSJoneRead") number(cfg.sj.limitOutSJoneRead,true);
    else if (flag=="--limitOutSJcollapsed") number(cfg.sj.limitOutSJcollapsed,true);
    else if (flag=="--winBinNbits") {
        number(cfg.windows.winBinNbits,true);
        if (cfg.windows.winBinNbits>32) invalid();
    } else if (flag=="--outFilterMismatchNoverLmax") {
        number(cfg.filter.outFilterMismatchNoverLmax);
        s.outFilterMismatchNoverLmax=cfg.filter.outFilterMismatchNoverLmax;
    } else if (flag=="--outFilterMatchNmin") {
        number(cfg.filter.outFilterMatchNmin);
        cfg.seeds.outFilterMatchNmin=cfg.filter.outFilterMatchNmin;
    } else if (flag=="--outFilterMultimapScoreRange") {
        number(cfg.selection.outFilterMultimapScoreRange);
        if (cfg.selection.outFilterMultimapScoreRange<0) invalid();
        s.outFilterMultimapScoreRange=cfg.selection.outFilterMultimapScoreRange;
    } else if (flag=="--outFilterIntronStrands")
        s.outFilterIntronStrands=choice({"None","RemoveInconsistentStrands"});
    else if (flag=="--outFilterIntronMotifs")
        s.outFilterIntronMotifs=choice({"None","RemoveNoncanonical","RemoveNoncanonicalUnannotated"});
    else if (flag=="--outSAMprimaryFlag")
        cfg.selection.outSAMprimaryFlag=choice({"OneBestScore","AllBestScore"});
    else if (flag=="--outMultimapperOrder")
        cfg.selection.outMultimapperOrder=choice({"Old_2.4","Random"});
    else if (flag=="--alignSoftClipAtReferenceEnds") s.alignSoftClipAtReferenceEnds=choice({"Yes","No"})=="Yes";
    else if (flag=="--alignInsertionFlush") s.insertion_flush_right=choice({"None","Right"})=="Right";
    else if (flag=="--alignSJstitchMismatchNmax") {
        for (auto& x : s.alignSJstitchMismatchNmax) number(x);
    } else if (flag=="--alignEndsProtrude") {
        number(cfg.stitch.protrusion_bases_max);
        const auto type=choice({"ConcordantPair","DiscordantPair"});
        cfg.stitch.protrusion_concordant_pair=cfg.stitch.protrusion_bases_max && type=="ConcordantPair";
    } else if (flag=="--alignEndsType") {
        const auto type=choice({"Local","EndToEnd","Extend5pOfRead1","Extend5pOfReads12","Extend3pOfRead1"});
        s.alignEndsType=type;
        auto& ends=cfg.stitch.force_end_extension;
        for (auto& mate : ends) mate.fill(type=="EndToEnd");
        if (type=="Extend5pOfRead1" || type=="Extend5pOfReads12") ends[0][0]=true;
        if (type=="Extend5pOfReads12") ends[1][0]=true;
        if (type=="Extend3pOfRead1") ends[0][1]=true;
    } else if (flag=="--outSJtype") j.enabled=choice({"None","Standard"})=="Standard";
    else if (flag=="--outSJfilterReads") j.unique_reads_only=choice({"Unique","All"})=="Unique";
    else if (flag=="--outSJfilterOverhangMin") thresholds(j.outSJfilterOverhangMin);
    else if (flag=="--outSJfilterCountUniqueMin") thresholds(j.outSJfilterCountUniqueMin);
    else if (flag=="--outSJfilterCountTotalMin") thresholds(j.outSJfilterCountTotalMin);
    else if (flag=="--outSJfilterDistToOtherSJmin") thresholds(j.outSJfilterDistToOtherSJmin);
    else if (flag=="--outSJfilterIntronMaxVsReadN") {
        j.outSJfilterIntronMaxVsReadN.clear();
        do { number(j.outSJfilterIntronMaxVsReadN.emplace_back()); } while (more());
    } else return false;
    return true;
}

} // namespace krinon::star2711b
