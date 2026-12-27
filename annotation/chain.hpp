#pragma once

#include <filesystem>

namespace krinon::star2711b {

// STAR liftOver maps GTF endpoints separately along one ordered chain per chromosome. It discards
// intervals contained entirely in a gap.
void liftOverGtf(const std::filesystem::path& chain,const std::filesystem::path& input,
                 const std::filesystem::path& output);

} // namespace krinon::star2711b
