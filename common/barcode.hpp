#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace krinon::star2711b {

struct BarcodeRead {
    std::string sequence,quality;
    std::uint32_t label=0; // Index into the optional String barcode dictionary.
};

// The mapper may process fragments out of order or reuse an alignment.
// Keep barcode ownership per input occurrence, outside the alignment cache.
struct SmartRead {
    std::uint32_t length=0;
    std::array<std::uint32_t,2> trim5{},trim3{};
};
struct BarcodeBatch {
    std::uint64_t first = 0, rna_q30=0, rna_bases=0;
    std::vector<BarcodeRead> reads;
    std::vector<SmartRead> smart;
};

} // namespace krinon::star2711b
