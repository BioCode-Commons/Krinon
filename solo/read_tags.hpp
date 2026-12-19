#pragma once

#include "barcode.hpp"
#include "../sam/model.hpp"

namespace krinon::star2711b::solo {

void appendBarcodeTags(const SoloOptions&,const Barcodes&,const BarcodeRead&,Match,
                       std::span<SamRecord>,const BarcodeParts* parts);

// Allocate these columns only after mapping, when the read count is known.
// A read keeps the same barcode and UMI for all mates and alignments.
class ReadTags {
public:
    void resize(std::size_t count);
    void set(std::size_t ordinal,std::uint64_t cell,std::uint32_t umi);
    void append(std::size_t ordinal,const Barcodes&,unsigned umi_length,std::string&) const;
private:
    std::vector<std::uint64_t> cells_;
    std::vector<std::uint32_t> umis_;
};

} // namespace krinon::star2711b::solo
