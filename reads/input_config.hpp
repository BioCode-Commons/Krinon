#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>
#include "../common/types.hpp"

namespace krinon::star2711b {

struct InputGroup {
    std::array<std::filesystem::path, 2> mate_paths; // Only [0] is used for SE.
    std::filesystem::path barcode;
};
struct InputSpec {
    Layout layout;
    std::vector<InputGroup> groups;
    std::vector<std::string> readFilesCommand;
    std::optional<std::uint64_t> readMapNumber;
    bool capture_originals=false;
    std::string separators; // Direct transport defaults to preserving the full header.
};

} // namespace krinon::star2711b
