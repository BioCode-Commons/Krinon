#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace krinon::star2711b {

// Optional original FASTQ text for --outReadsUnmapped. Keep both ends,
// including any original name suffixes, until the pair's fate is known.
struct OriginalReads {
    struct Mate { std::string header, sequence, quality; };
    std::uint64_t first=0;
    std::vector<std::array<Mate,2>> reads;
    std::array<std::string,2> output;
    std::vector<std::array<std::string,2>> tags; // Original SAM attributes indexed by read and mate.
};

} // namespace krinon::star2711b
