#pragma once

#include <filesystem>
#include <string_view>

namespace krinon::star2711b {

// Krinon shares immutable packed indexes via the system's file page cache.
// No global names, lock files or writable shared mappings are required.
enum class GenomeLoad { NoSharedMemory, LoadAndKeep, LoadAndRemove, LoadAndExit, Remove };
GenomeLoad parseGenomeLoad(std::string_view mode);
void manageGenomeCache(const std::filesystem::path& directory, bool preload, bool native,
                       unsigned threads=1, bool capped=false);

} // namespace krinon::star2711b
