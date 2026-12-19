#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace krinon::star2711b {

struct BarcodeRead { std::string sequence, quality; };

// The mapper may process fragments out of order or reuse an alignment.
// Keep barcode ownership per input occurrence, outside the alignment cache.
struct BarcodeBatch {
    std::uint64_t first = 0, rna_q30=0, rna_bases=0;
    std::vector<BarcodeRead> reads;
};

} // namespace krinon::star2711b
