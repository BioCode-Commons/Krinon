#include "../common/directories.hpp"
#include "bam_options.hpp"

#include <charconv>
#include <stdexcept>

namespace krinon::star2711b {

void BamProcessing::parse(std::string_view option,int argc,char** argv,int& i) {
    auto fail=[&] { return std::invalid_argument("invalid "+std::string(option)); };
    const auto more=[&] { return i<argc && !std::string_view(argv[i]).starts_with("--"); };
    if (!more()) throw fail();
    const std::string_view value(argv[i++]);
    using S=bam::SignalOptions;
    if (option=="--inputBAMfile") source=value;
    else if (option=="--outWigType") {
        if (value=="None") signal.format=S::Disabled;
        else if (value=="bedGraph") signal.format=S::BedGraph;
        else if (value=="wiggle") signal.format=S::Wiggle;
        else throw fail();
        signal.mode=S::Full;
        if (more()) {
            const std::string_view mode(argv[i++]);
            if (mode=="read1_5p") signal.mode=S::FirstBase;
            else if (mode=="read2") signal.mode=S::SecondMate;
            else throw fail();
        }
    } else if (option=="--outWigReferencesPrefix") signal.reference_prefix=value;
    else if (option=="--outWigNorm") {
        signal.rpm=value=="RPM";
        if (!signal.rpm && value!="None") throw fail();
    } else if (option=="--outWigStrand") {
        signal.stranded=value=="Stranded";
        if (!signal.stranded && value!="Unstranded") throw fail();
    } else if (option=="--bamRemoveDuplicatesType") {
        duplicates.enabled=value!="-";
        duplicates.mark_multiple=value=="UniqueIdentical";
        if (duplicates.enabled && !duplicates.mark_multiple && value!="UniqueIdenticalNotMulti") throw fail();
    } else if (option=="--bamRemoveDuplicatesMate2basesN") {
        const auto [p,e]=std::from_chars(value.data(),value.data()+value.size(),duplicates.mate2_bases);
        if (p!=value.end() || e!=std::errc{}) throw fail();
    } else throw fail();
}

void BamProcessing::process(const std::string& prefix,unsigned threads) const {
    if (source.empty() || source=="-") throw std::invalid_argument("--inputBAMfile required");
    const auto parent=std::filesystem::path(prefix+"Signal").parent_path();
    if (!parent.empty()) krinon::star2711b::createRunDirectories(parent);
    if (signal.format!=bam::SignalOptions::Disabled) bam::writeSignal(source,prefix,signal,threads);
    else if (duplicates.enabled) bam::markDuplicates(source,prefix,duplicates,threads);
    else throw std::invalid_argument("select --outWigType or --bamRemoveDuplicatesType");
}

} // namespace krinon::star2711b
