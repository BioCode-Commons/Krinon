#pragma once

#include <filesystem>
#include "types.hpp"

namespace krinon::star2711b {

Result<FileIdentity> identifyFile(const std::filesystem::path& path);

} // namespace krinon::star2711b
