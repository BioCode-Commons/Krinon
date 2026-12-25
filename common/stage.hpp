#pragma once

#include "types.hpp"

namespace krinon::star2711b {

// Numeric values are part of the STAR trace format. They describe the
// mapping outcome of one fragment, independently of process exit status.
namespace legacy_marker {
inline constexpr std::uint64_t no_seed_hits = 999901;
inline constexpr std::uint64_t no_stitched_alignment = 999903;
inline constexpr std::uint64_t no_eligible_split = 999904;
inline constexpr std::uint64_t window_full_of_anchors = 999905;
inline constexpr std::uint64_t read_too_short = 999910;
} // namespace legacy_marker

struct StageMarkers {
    std::uint64_t legacy_map_marker; // Retain STAR marker codes and their precedence.
    bool normal_early_stop; // Algorithmic termination is not a process failure.
    std::vector<Diagnostic> diagnostics; // Includes legacy warning-and-truncation events.
};

} // namespace krinon::star2711b
