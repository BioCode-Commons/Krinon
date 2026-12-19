#pragma once

#include <cstdint>
#include <filesystem>
#include <string>
#include <optional>
#include "../common/types.hpp"
#include "mapping_backends.hpp"
#include "two_pass.hpp"
#include "align_config.hpp"
#include "quant_config.hpp"
#include "../sam/attributes.hpp"
#include "../reads/input_config.hpp"
#include "../output/options.hpp"
#include "../pipeline/paired_end/overlap_config.hpp"

namespace krinon::star2711b {

struct PairedSamOptions {
    std::filesystem::path genome_dir;
    std::filesystem::path mate1_fastq, mate2_fastq;
    std::filesystem::path output_sam;
    std::string command_line;
    std::uint32_t threads = 1;
    std::string io_backend = "pread";
    // Empty preserves the legacy explicit-SAM-path API's auxiliary filenames.
    std::optional<std::string> outFileNamePrefix;
    bool outSAMunmappedWithin = true;
    std::string outSAMorder = "Paired";
    MappingBackendOptions mapping_backends;
    OverlapConfig overlap{};
    OutputOptions output{};
    std::optional<std::uint64_t> read_limit;
    std::vector<std::array<std::filesystem::path, 2>> more_inputs;
    JunctionOptions junctions{};
    QuantOptions quant{};
    SamAttributes attributes{};
    ReadOptions reads{};
    AlignConfig align{};
};

struct PairedSamReport {
    std::uint64_t pairs = 0;
    std::uint64_t records = 0;
    double initialization_seconds = 0, mapping_wall_seconds = 0;
};

Result<PairedSamReport> runPairedSam(const PairedSamOptions&);

} // namespace krinon::star2711b
