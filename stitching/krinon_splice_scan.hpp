#pragma once

#include "../common/types.hpp"
#include <span>
#include <string_view>

namespace krinon::star2711b::krinon_stitch::splice_scan {

struct Input {
    std::span<const BaseCode> read, genome;
    std::uint64_t read_start, donor_start, acceptor_start;
    int begin, end; // End is exclusive; like the legacy do/while, scan at least once.
    bool intron;
    Score noncanonical, gcag, atac;
};
struct Output {
    Score best = -999999;
    int split = 0, motif = 999;
    Score selected_penalty = 0;
    bool operator==(const Output&) const = default;
};
enum class Mode { Scalar, Avx2 };

// As in the original loop, the caller supplies valid scalar-access coordinates
// and scores whose int32 additions do not overflow. SIMD additionally proves
// every load is inside the supplied spans and every int16 sum is representable.
Output scanScalar(const Input&);
Output scanAvx2(const Input&); // Safe scalar fallback on unsupported CPUs/inputs.
Output scanConfigured(const Input&);
bool avx2Supported() noexcept;
Result<Mode> resolveMode(std::string_view requested, bool avx2_available);
Status initialize(); // Parse once, reject invalid configuration, log actual mode.

} // namespace krinon::star2711b::krinon_stitch::splice_scan
