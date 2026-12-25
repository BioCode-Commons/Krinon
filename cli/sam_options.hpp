#pragma once

#include <cstddef>
#include <string_view>

namespace krinon::star2711b {

struct OutputOptions;
struct SamAttributes;
struct SoloOptions;

void parseSamOption(SamAttributes&, std::string_view flag, int argc, char** argv, int& i);
void finishSamOptions(SamAttributes&, const OutputOptions&, std::size_t files, SoloOptions&);

} // namespace krinon::star2711b
