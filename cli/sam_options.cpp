#include "sam_options.hpp"
#include "../runtime/single_alignment.hpp"

#include <algorithm>
#include <charconv>
#include <fstream>
#include <stdexcept>

namespace krinon::star2711b {

void parseSamOption(SamAttributes& a,std::string_view flag,int argc,char** argv,int& i) {
    const auto more=[&](){return i<argc && !std::string_view(argv[i]).starts_with("--");};
    const auto fail=[&](){return std::invalid_argument("invalid or unsupported "+std::string(flag));};
    const auto next=[&]()->std::string_view {
        if (!more()) throw fail();
        return argv[i++];
    };
    const auto number=[&](auto& value,std::uint64_t max) {
        auto s=next();
        if (s=="-1" && flag=="--outSAMmultNmax") {value=max; return;}
        auto [p,e]=std::from_chars(s.begin(),s.end(),value);
        if (e!=std::errc{} || p!=s.end() || value>max) throw fail();
    };
    if (flag=="--readNameSeparator") {
        a.separators.clear();
        do {
            const auto s=next();
            if (s=="space") a.separators+=' ';
            else if (s.size()==1) a.separators+=s;
            else if (s!="none") throw fail();
        } while (more());
        return;
    }
    if (flag=="--outReadsUnmapped") {
        auto mode=next();
        if (mode!="Fastx" && mode!="None") throw fail();
        a.fastx=mode=="Fastx";
        return;
    }
    a.custom=true;
    if (flag=="--outSAMattributes") {
        a.tags.clear();
        do { a.tags.emplace_back(next()); } while (more());
        if (a.tags.size()==1) {
            if (a.tags.front()=="Standard") a.tags={"NH","HI","AS","nM"};
            else if (a.tags.front()=="All") a.tags={"NH","HI","AS","nM","NM","MD","jM","jI","MC","ch"};
            else if (a.tags.front()=="None") a.tags.clear();
        }
    } else if (flag=="--outSAMattrIHstart") number(a.hi_start,INT32_MAX);
    else if (flag=="--outSAMmapqUnique") number(a.unique_mapq,255);
    else if (flag=="--outSAMflagAND") number(a.flag_and,65535);
    else if (flag=="--outSAMflagOR") number(a.flag_or,65535);
    else if (flag=="--outSAMmultNmax") number(a.max_hits,UINT64_MAX);
    else if (flag=="--outSAMreadID") {
        auto id=next();
        if (id!="Standard" && id!="Number") throw fail();
        a.number=id=="Number";
    } else if (flag=="--outSAMstrandField") {
        auto mode=next();
        if (mode!="None" && mode!="intronMotif") throw fail();
        a.strand=mode=="intronMotif";
    } else if (flag=="--outSAMheaderHD" || flag=="--outSAMheaderPG") {
        auto& line=flag=="--outSAMheaderHD" ? a.hd : a.pg;
        line=next();
        while (more()) { line+='\t'; line+=next(); }
        if (line=="-") line.clear();
    } else if (flag=="--outSAMheaderCommentFile") {
        const std::string path(next());
        a.comments.clear();
        if (path=="-") return;
        std::ifstream in(path);
        if (!in) throw std::runtime_error("cannot read header comments: "+path);
        std::string line;
        while (std::getline(in,line)) if (!line.empty()) a.comments.push_back(line);
    } else if (flag=="--outSAMattrRGline") {
        a.groups.clear(); a.group_ids.clear();
        do {
            const auto id=next();
            if (id=="-" && a.groups.empty()) return;
            if (!id.starts_with("ID:") || id.size()==3) throw fail();
            a.groups.emplace_back(id);
            a.group_ids.emplace_back(id.substr(3));
            while (more() && std::string_view(argv[i])!=",") {
                a.groups.back()+='\t';
                a.groups.back()+=next();
            }
            if (!more()) break;
            ++i;
        } while (true);
    } else throw fail();
}

void finishSamOptions(SamAttributes& a,const OutputOptions& output,std::size_t files,SoloOptions& solo) {
    const bool bam=output.bam_unsorted || output.bam_sorted;
    a.bam=bam;
    if (a.wasp) {
        if (!bam || a.vcf.empty()) throw std::invalid_argument("WASP requires --varVCFfile and BAM output");
        a.custom=true;
        if (std::find(a.tags.begin(),a.tags.end(),"vW")==a.tags.end()) a.tags.push_back("vW");
    }
    if (!a.custom) return;
    if (a.groups.size()>1 && a.groups.size()!=files)
        throw std::invalid_argument("provide one read group per FASTQ group");
    for (auto& s : a.tags) {
        if (s=="XS") a.strand=true;
        else if (s=="RG" && a.groups.empty()) throw std::invalid_argument("RG requires --outSAMattrRGline");
        else if (s=="CR" || s=="CY" || s=="UR" || s=="UY" || s=="CB" || s=="UB" ||
                 s=="GX" || s=="GN" || s=="sS" || s=="sQ" || s=="sM") {
            if (!bam || !solo.enabled || solo.smart) throw std::invalid_argument("solo BAM output required for "+s);
            if (s=="UB" || (s=="CB" && !solo.tag_only)) {
                if (solo.tag_only || !solo.gene_first || !output.bam_sorted)
                    throw std::invalid_argument("corrected CB/UB require quantification and sorted BAM");
                solo.corrected=true;
            } else if (s=="GX" || s=="GN") {
                if (solo.tag_only || !solo.gene_first) throw std::invalid_argument("GX/GN require a gene feature first");
                solo.gene_tags=true;
            } else {
                solo.raw_tags.push_back(s);
                solo.match_tag|=s=="sM";
            }
        }
        else if (s=="vG" || s=="vA" || s=="vW") {
            if (!bam || a.vcf.empty()) throw std::invalid_argument(s+" requires BAM and --varVCFfile");
            if (s=="vW" && !a.wasp) throw std::invalid_argument("vW requires --waspOutputMode SAMtag");
        }
        else if (s=="ch" || s=="rB" || s=="cN") {
            if (!bam) throw std::invalid_argument("BAM output required for "+s);
        } else if (s!="NH" && s!="HI" && s!="AS" && s!="nM" && s!="NM" && s!="MD" &&
                   s!="jM" && s!="jI" && s!="MC" && s!="RG")
            throw std::invalid_argument("unsupported --outSAMattributes tag "+s);
    }
    const auto include=[&](std::string name) {
        if (std::find(a.tags.begin(),a.tags.end(),name)==a.tags.end()) a.tags.push_back(name);
    };
    if (!a.groups.empty() && !a.manifest) include("RG");
    if (a.strand) include("XS");
}

} // namespace krinon::star2711b
