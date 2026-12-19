#pragma once

#include "../runtime/align_config.hpp"
#include <string_view>

namespace krinon::star2711b {

bool parseAlignOption(AlignConfig&,std::string_view,int,char**,int&);

} // namespace krinon::star2711b
