#pragma once

#include "../bam/processing.hpp"

namespace krinon::star2711b {

struct BamProcessing {
    bam::SignalOptions signal;
    bam::DuplicateOptions duplicates;
    bool standalone=false;
    std::filesystem::path source;
    void parse(std::string_view,int argc,char**,int& i);
    void process(const std::string& prefix,unsigned threads) const;
};

} // namespace krinon::star2711b
