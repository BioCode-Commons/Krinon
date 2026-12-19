#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <memory>
#include <string>
#include <vector>
#include "../common/types.hpp"

namespace krinon::star2711b {

struct InputGroup {
    std::array<std::filesystem::path, 2> mate_paths; // Only [0] is used for SE.
    std::filesystem::path barcode;
};
struct ReadClipping;
struct AlignmentInput {
    bool enabled=false,paired=false,binary=false,capture_tags=false;
    std::vector<std::string> sequence,quality;
};
struct BatchLimits {
    std::uint64_t input_bytes=UINT64_MAX, max_fragments=UINT64_MAX;
    std::uint32_t suffix_limit=UINT32_MAX;
    std::uint64_t min_overlap=0;
    bool equal_mates=false;
    bool enabled() const { return suffix_limit!=UINT32_MAX || input_bytes!=UINT64_MAX || max_fragments!=UINT64_MAX || equal_mates; }
};
struct ReadOptions {
    AlignmentInput alignment;
    std::vector<std::string> command;
    int quality_shift=0;
    BatchLimits limits{};
    std::shared_ptr<const ReadClipping> clipping;
};
struct BarcodeInput {
    bool smart=false;
    unsigned quality_base=33;
    std::shared_ptr<std::vector<std::string>> string_labels;
    unsigned umi_length=0;
    unsigned mate=0; // 1-based embedded barcode, 0 for an external file
    std::size_t length=0;
    std::shared_ptr<const ReadClipping> clipping;
};
struct InputSpec {
    Layout layout;
    std::vector<InputGroup> groups;
    std::vector<std::string> readFilesCommand;
    std::optional<std::uint64_t> readMapNumber;
    int quality_shift=0;
    BatchLimits limits{};
    bool capture_originals=false;
    std::string separators; // Direct transport defaults to preserving the full header.
    BarcodeInput barcode;
    AlignmentInput alignment;
};

} // namespace krinon::star2711b
