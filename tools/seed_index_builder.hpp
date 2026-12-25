#pragma once

#include <filesystem>
#include <string_view>

namespace krinon::star2711b::seed_index {

enum class Layout { Hybrid, Deep, Lanes, Sparse, Layer };

// Publish a new directory only after all files have been completed.
// Unchanged artifacts remain symlinks to the original genome directory.
void build(const std::filesystem::path& source, const std::filesystem::path& output,
           unsigned threads, Layout layout);

} // namespace krinon::star2711b::seed_index
