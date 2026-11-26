#pragma once

int runAlignSingleSam(int argc, char** argv);

namespace krinon::star2711b { struct SingleSamOptions; }
int runAlignSingleSam(const krinon::star2711b::SingleSamOptions&, bool runtime_profile);
