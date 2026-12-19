#include "solo.hpp"

#include <charconv>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace krinon::star2711b {

void parseSoloOption(SoloOptions& o,std::string_view flag,int argc,char** argv,int& i) {
    const auto more=[&]() { return i<argc && !std::string_view(argv[i]).starts_with("--"); };
    const auto fail=[&]() { return std::invalid_argument("invalid or unsupported "+std::string(flag)); };
    const auto next=[&]() {
        if (!more()) throw fail();
        return std::string_view(argv[i++]);
    };
    auto number=[&]<class T>(T& x) {
        const auto s=next();
        auto [p,e]=std::from_chars(s.begin(),s.end(),x);
        if (e!=std::errc{} || p!=s.end() || !std::isfinite(x)) throw fail();
    };
    if (flag=="--soloType") {
        const auto type=next();
        o.tag_only=type=="CB_samTagOut";
        o.smart=type=="SmartSeq";
        o.complex=type=="CB_UMI_Complex";
        o.enabled=o.tag_only || o.smart || o.complex || type=="CB_UMI_Simple" || type=="Droplet";
        if (!o.enabled && type!="None") throw fail();
    } else if (flag=="--soloCBwhitelist") {
        o.whitelist_parts.clear();
        do { o.whitelist_parts.emplace_back(next()); } while (more());
        o.whitelist=o.whitelist_parts.front();
    } else if (flag=="--soloCBposition") {
        o.cb_positions.clear();
        do { o.cb_positions.emplace_back(next()); } while (more());
    } else if (flag=="--soloUMIposition") o.umi_position=next();
    else if (flag=="--soloAdapterSequence") {
        o.adapter=next();
        if (o.adapter=="-") o.adapter.clear();
    } else if (flag=="--soloAdapterMismatchesNmax") number(o.adapter_mismatches);
    else if (flag=="--soloCBstart") number(o.cb_start);
    else if (flag=="--soloCBlen") number(o.cb_len);
    else if (flag=="--soloUMIstart") number(o.umi_start);
    else if (flag=="--soloUMIlen") number(o.umi_len);
    else if (flag=="--soloBarcodeReadLength") number(o.read_length);
    else if (flag=="--soloBarcodeMate") number(o.barcode_mate);
    else if (flag=="--soloCBtype") {
        const auto mode=next();
        if (mode=="String") o.string_labels=std::make_shared<std::vector<std::string>>();
        else if (mode=="Sequence") o.string_labels.reset();
        else throw fail();
    }
    else if (flag=="--soloStrand") {
        const auto s=next();
        if (s=="Forward") o.strand=1;
        else if (s=="Reverse") o.strand=2;
        else if (s=="Unstranded") o.strand=0;
        else throw fail();
    } else if (flag=="--soloClusterCBfile") {
        o.clusters=next();
        if (o.clusters=="-") o.clusters.clear();
    } else if (flag=="--soloFeatures") {
        o.features.clear();
        o.junctions=o.velocity=o.transcript3p=false;
        if (!more()) throw fail();
        o.gene_first=std::string_view(argv[i])!="SJ" && std::string_view(argv[i])!="Velocyto";
        do {
            const auto name=next();
            if (name=="Velocyto") { o.velocity=true; continue; }
            if (name=="Transcript3p") {
                if (o.features.empty()) o.gene_first=false;
                o.transcript3p=true;
                continue;
            }
            if (name=="SJ") { o.junctions=true; continue; }
            const auto it=std::find(featureNames.begin(),featureNames.end(),name);
            if (it==featureNames.end()) throw fail();
            const auto feature=static_cast<GeneFeature>(it-featureNames.begin());
            if (!o.has(feature)) o.features.push_back(feature);
        } while (more());
    } else if (flag=="--soloCBmatchWLtype") {
        const auto m=next();
        if (m=="EditDist_2") o.match=BarcodeMatch::EditTwo;
        else if (m=="Exact") o.match=BarcodeMatch::Exact;
        else if (m=="1MM") o.match=BarcodeMatch::Single;
        else if (m=="1MM_multi") o.match=BarcodeMatch::Multi;
        else if (m=="1MM_multi_pseudocounts") o.match=BarcodeMatch::Pseudocount;
        else if (m=="1MM_multi_Nbase_pseudocounts") o.match=BarcodeMatch::PseudocountN;
        else throw fail();
    } else if (flag=="--soloUMIdedup") {
        o.dedup_modes.clear();
        do {
            const auto it=std::find(dedupNames.begin(),dedupNames.end(),next());
            if (it==dedupNames.end()) throw fail();
            const auto mode=static_cast<UmiDedup>(it-dedupNames.begin());
            if (std::find(o.dedup_modes.begin(),o.dedup_modes.end(),mode)!=o.dedup_modes.end())
                throw fail();
            o.dedup_modes.push_back(mode);
        } while (more());
        o.dedup=o.dedup_modes.front();
    } else if (flag=="--soloUMIfiltering") {
        const auto m=next();
        if (m=="-") o.filtering=UmiFilter::None;
        else if (m=="MultiGeneUMI") o.filtering=UmiFilter::MultiGene;
        else if (m=="MultiGeneUMI_All") o.filtering=UmiFilter::MultiGeneAll;
        else if (m=="MultiGeneUMI_CR") o.filtering=UmiFilter::CellRanger;
        else throw fail();
    } else if (flag=="--soloCellFilter") {
        o.cells={};
        const auto mode=next();
        if (mode=="None") o.cells.mode=CellFilter::None;
        else if (mode=="TopCells") {
            o.cells.mode=CellFilter::Top;
            number(o.cells.cells);
        } else if (mode=="CellRanger2.2" || mode=="EmptyDrops_CR") {
            if (mode=="EmptyDrops_CR") o.cells.mode=CellFilter::EmptyDrops;
            if (more()) {
                number(o.cells.cells);
                number(o.cells.percentile);
                number(o.cells.ratio);
                if (mode=="EmptyDrops_CR") {
                    auto& f=o.cells;
                    number(f.empty_begin); number(f.empty_end); number(f.umi_min); number(f.min_fraction);
                    number(f.max_candidates); number(f.fdr); number(f.simulations);
                    if (f.empty_begin>=f.empty_end || !f.umi_min || f.min_fraction<0 || f.min_fraction>1 ||
                        f.fdr<0 || f.fdr>1 || !f.simulations) throw fail();
                }
            }
            if (o.cells.ratio<1 || o.cells.percentile<0 || o.cells.percentile>1) throw fail();
        } else throw fail();
    } else if (flag=="--soloOutFileNames") {
        unsigned n=0;
        do {
            if (n>=o.names.size()) throw fail();
            o.names[n++]=next();
        } while (more());
    } else if (flag=="--soloOutFormatFeaturesGeneField3") o.field3=next();
    else if (flag=="--soloMultiMappers") {
        o.distributions.clear();
        do {
            const auto name=next();
            if (name=="Unique") continue;
            auto it=std::find(distributionNames.begin(),distributionNames.end(),name);
            if (it==distributionNames.end()) throw fail();
            const auto mode=static_cast<Distribution>(it-distributionNames.begin());
            if (std::find(o.distributions.begin(),o.distributions.end(),mode)!=o.distributions.end()) throw fail();
            o.distributions.push_back(mode);
        } while (more());
    }
    else if (flag=="--soloCellReadStats") {
        const auto name=next();
        if (name!="None" && name!="Standard") throw fail();
        o.read_stats=name=="Standard";
    } else if (flag=="--genomeChrSetMitochondrial") {
        o.mitochondrial.clear();
        do { o.mitochondrial.emplace_back(next()); } while (more());
    }
    else throw fail();
}

int runSoloFiltering(int argc,char** argv) {
    try {
        SoloOptions options;
        std::filesystem::path input;
        std::string prefix;
        for (int i=1;i<argc;) {
            const std::string_view flag=argv[i++];
            if (flag=="--runMode" && i+2<argc && std::string_view(argv[i])=="soloCellFiltering") {
                ++i;
                input=argv[i++];
                prefix=argv[i++];
            } else if ((flag=="--outFileNamePrefix" || flag=="--runThreadN") && i<argc) ++i;
            else if (flag=="--soloOutFileNames" || flag=="--soloCellFilter")
                parseSoloOption(options,flag,argc,argv,i);
            else throw std::invalid_argument("invalid filtering option "+std::string(flag));
        }
        if (input.empty() || prefix.empty() || options.cells.mode==CellFilter::None)
            throw std::invalid_argument("expected raw matrix directory, output prefix and cell filter");
        runCellFiltering(input,prefix,options);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "soloCellFiltering: " << error.what() << '\n';
        return 2;
    }
}

void prepareSolo(SoloOptions& o,std::vector<std::string>& files,bool alignment) {
    if (!o.enabled) {
        if (files.size()>2) throw std::invalid_argument("more than two RNA FASTQ files");
        return;
    }
    if (o.string_labels && (!alignment || o.smart || o.complex || o.tag_only || o.whitelist!="None"))
        throw std::invalid_argument("String barcodes require CB_UMI_Simple, SAM/BAM input and --soloCBwhitelist None");
    if (!o.distributions.empty() && (o.smart || o.tag_only))
        throw std::invalid_argument("SmartSeq and CB_samTagOut require --soloMultiMappers Unique");
    if (o.smart) {
        if (alignment || o.velocity || o.barcode_mate || files.size()>2)
            throw std::invalid_argument("SmartSeq requires one or two RNA reads without barcode input or Velocyto");
        const auto supported=[](auto d){return d==UmiDedup::Exact || d==UmiDedup::None;};
        if (!supported(o.dedup) || !std::all_of(o.dedup_modes.begin(),o.dedup_modes.end(),supported))
            throw std::invalid_argument("SmartSeq requires --soloUMIdedup Exact or NoDedup");
        return;
    }
    if (o.complex) {
        if (o.barcode_mate || o.cb_positions.empty() || o.cb_positions.size()!=o.whitelist_parts.size() ||
            o.umi_position.empty() || o.whitelist=="None")
            throw std::invalid_argument("CB_UMI_Complex needs one whitelist per CB position and a UMI position");
        if (o.match!=BarcodeMatch::Exact && o.match!=BarcodeMatch::Single && o.match!=BarcodeMatch::EditTwo)
            throw std::invalid_argument("CB_UMI_Complex requires --soloCBmatchWLtype Exact, 1MM or EditDist_2");
        o.read_length=0;
    } else if (o.whitelist_parts.size()>1 || o.match==BarcodeMatch::EditTwo) {
        throw std::invalid_argument("multiple whitelists and EditDist_2 require CB_UMI_Complex");
    }
    if (o.tag_only) {
        if (o.match!=BarcodeMatch::Exact && o.match!=BarcodeMatch::Single)
            throw std::invalid_argument("CB_samTagOut requires --soloCBmatchWLtype Exact or 1MM");
        o.features.clear();
        o.junctions=o.velocity=o.transcript3p=false;
    }
    if (o.transcript3p && (!o.has(GeneFeature::Gene) || o.smart || o.complex || o.whitelist=="None"))
        throw std::invalid_argument("Transcript3p requires Gene and a simple barcode whitelist");
    if (o.velocity && !o.has(GeneFeature::Gene))
        throw std::invalid_argument("--soloFeatures Velocyto requires Gene");
    if (o.barcode_mate) {
        if (o.tag_only || files.size()>2 || o.barcode_mate>files.size())
            throw std::invalid_argument("--soloBarcodeMate requires an RNA mate and CB_UMI_Simple");
        o.read_length=0;
    }
    if ((!alignment && !o.barcode_mate && files.size()<2) || o.whitelist.empty() || o.whitelist=="-")
        throw std::invalid_argument("provide a barcode FASTQ and --soloCBwhitelist FILE or None");
    if (!o.cb_start || !o.cb_len || o.cb_len>31 || !o.umi_start || !o.umi_len || o.umi_len>16)
        throw std::invalid_argument("invalid barcode or UMI position or length");
    if (o.filtering==UmiFilter::CellRanger && (o.dedup!=UmiDedup::CellRanger || o.dedup_modes.size()>1))
        throw std::invalid_argument("MultiGeneUMI_CR requires --soloUMIdedup 1MM_CR");
    if (o.read_length==1) o.read_length=o.cb_len+o.umi_len;
    const auto end=std::max(std::uint64_t(o.cb_start)+o.cb_len,std::uint64_t(o.umi_start)+o.umi_len)-1;
    if ((o.read_length && end>o.read_length) || end>1000000)
        throw std::invalid_argument("barcode or UMI outside barcode read");
    if (alignment || o.barcode_mate) return;
    std::string_view list=files.back();
    for (;;) {
        const auto pos=list.find(',');
        if (!pos || list.empty()) throw std::invalid_argument("empty barcode file name");
        o.files.emplace_back(list.substr(0,pos));
        if (pos==list.npos) break;
        list.remove_prefix(pos+1);
    }
    files.pop_back();
}

} // namespace krinon::star2711b
