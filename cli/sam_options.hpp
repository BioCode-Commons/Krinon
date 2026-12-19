#pragma once

#include "../runtime/single_alignment.hpp"

namespace krinon::star2711b {

void parseSamOption(SamAttributes&,std::string_view flag,int argc,char** argv,int& i);
void finishSamOptions(SamAttributes&,bool bam,std::size_t files);

} // namespace krinon::star2711b
