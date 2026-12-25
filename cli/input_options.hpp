#pragma once

#include "../reads/input_config.hpp"
#include "../sam/attributes.hpp"

#include <string>
#include <string_view>
#include <vector>

namespace krinon::star2711b {

struct InputOptions {
    std::string manifest, prefix, shell;
    ReadOptions reads;
    void parse(std::string_view flag, int argc, char** argv, int& i);
    void prepare(std::vector<std::string>& files, SamAttributes& attrs, bool two_pass);
};

} // namespace krinon::star2711b
