#pragma once

#include <filesystem>
#include <string_view>

namespace krinon::star2711b {

// The system page cache shares immutable packed indexes across processes through read-only file
// mappings.
enum class GenomeLoad { NoSharedMemory, LoadAndKeep, LoadAndRemove, LoadAndExit, Remove };
GenomeLoad parseGenomeLoad(std::string_view mode);
void manageGenomeCache(const std::filesystem::path& directory, bool preload, bool native,
                       unsigned threads=1, bool capped=false);

} // namespace krinon::star2711b
