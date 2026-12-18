#pragma once

#include <string_view>
namespace krinon::star2711b { struct OverlapConfig; }
bool parseOverlapOption(std::string_view flag, std::string_view token,
                        krinon::star2711b::OverlapConfig&);

int runAlignPairedSam(int argc, char** argv);

namespace krinon::star2711b { struct PairedSamOptions; }
int runAlignPairedSam(const krinon::star2711b::PairedSamOptions&, bool runtime_profile);
