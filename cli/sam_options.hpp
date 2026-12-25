#pragma once

#include "../output/options.hpp"
#include "../sam/attributes.hpp"
#include "../solo/config.hpp"

#include <string_view>

namespace krinon::star2711b {

void parseSamOption(SamAttributes&,std::string_view flag,int argc,char** argv,int& i);
void finishSamOptions(SamAttributes&,const OutputOptions&,std::size_t files,SoloOptions&);

} // namespace krinon::star2711b
