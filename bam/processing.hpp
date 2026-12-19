#pragma once

#include <cstdint>
#include <filesystem>
#include <string>

namespace krinon::star2711b::bam {

struct SignalOptions {
    enum Format { Disabled, BedGraph, Wiggle } format=Disabled;
    enum Mode { Full, FirstBase, SecondMate } mode=Full;
    bool stranded=true, rpm=true;
    std::string reference_prefix="-";
};
struct DuplicateOptions {
    bool enabled=false, mark_multiple=false;
    unsigned mate2_bases=0;
    std::uint64_t limit=0;
    int compression=1;
};

void writeSignal(const std::filesystem::path&,const std::string& prefix,const SignalOptions&,unsigned threads);
void markDuplicates(const std::filesystem::path&,const std::string& prefix,const DuplicateOptions&,unsigned threads);

} // namespace krinon::star2711b::bam
