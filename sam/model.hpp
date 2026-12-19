#pragma once

#include <array>
#include <functional>
#include <memory>
#include <string_view>
#include <cstdint>
#include <string>
#include <vector>
#include "../common/types.hpp"

namespace krinon::star2711b {

struct CigarOperation { std::uint64_t length; char operation; };
struct SamAuxField {
    std::array<char, 2> tag;
    char type; // SAM type letter; numeric array subtype stays inside encoded_value.
    std::string encoded_value; // Exact STAR text; no lossy parsing or canonicalization.
};
struct SamRecord {
    FragmentId fragment;
    MateId mate;
    std::uint64_t alignment_ordinal;
    std::string qname;
    std::uint16_t flag;
    std::string rname;
    std::uint64_t position_1based; // Zero means unavailable, as required by SAM.
    std::uint8_t mapq;
    std::vector<CigarOperation> cigar; // Empty encodes '*'.
    std::string rnext; // Preserve '*', '=', or the exact reference name.
    std::uint64_t mate_position_1based;
    std::int64_t template_length;
    std::string sequence, quality; // Already oriented; '*' is preserved literally.
    std::vector<SamAuxField> tags;
    bool negative_zero_tlen=false; // STAR emits "-0" in SAM for a reversed zero-length span.
    std::uint32_t read_origin=0; // Offset in the oriented read pair for rB, including the spacer.
};
struct UnmappedFastxRecord { MateId mate; std::string encoded_record; };
struct OutputDisposition {
    std::array<bool, 2> mate_mapped;
    int legacy_unmap_type_after_output; // Includes one-mate-mapped PE state 4.
    bool count_as_unmapped_all;
    bool chimeric=false; // WithinBAM replaced the ordinary alignment.
};
// A junction record can require raw barcode fields that are only available
// when this fragment reaches the single-cell processor.
using BarcodeWriter = std::function<void(std::string_view,std::string_view)>;
struct ProjectedOutput {
    std::vector<SamRecord> records;
    std::vector<UnmappedFastxRecord> unmapped;
    OutputDisposition disposition;
    std::uint32_t best_ordinal=0; // The best alignment need not be the first or the primary.
    std::shared_ptr<BarcodeWriter> barcode_writer;
    bool projected_pair=false; // Quantification needs the origin of the selected records.
};

} // namespace krinon::star2711b
