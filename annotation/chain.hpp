#pragma once

#include <filesystem>

namespace krinon::star2711b {

// STAR liftOver uses one ordered chain per chromosome and transforms GTF
// endpoints separately. An interval wholly within a gap is not transferred.
void liftOverGtf(const std::filesystem::path& chain,const std::filesystem::path& input,
                 const std::filesystem::path& output);

} // namespace krinon::star2711b
