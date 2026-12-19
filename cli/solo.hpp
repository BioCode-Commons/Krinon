#pragma once

#include "../runtime/quant_config.hpp"

#include <string_view>

namespace krinon::star2711b {

void parseSoloOption(SoloOptions&,std::string_view flag,int argc,char** argv,int& i);
int runSoloFiltering(int argc,char** argv);
void prepareSolo(SoloOptions&,std::vector<std::string>& files,bool alignment=false);

} // namespace krinon::star2711b
