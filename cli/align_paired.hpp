#pragma once

int runAlignPairedSam(int argc, char** argv);

namespace krinon::star2711b { struct PairedSamOptions; }
int runAlignPairedSam(const krinon::star2711b::PairedSamOptions&, bool runtime_profile);
