#pragma once

#include "../runtime/single_alignment.hpp"

namespace krinon::star2711b {

struct InputOptions {
    std::string manifest, prefix;
    ReadOptions reads;
    void parse(std::string_view flag,int argc,char** argv,int& i);
    void prepare(std::vector<std::string>& files,SamAttributes& attrs,bool two_pass) const;
};

} // namespace krinon::star2711b
