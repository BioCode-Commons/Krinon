#pragma once
#include "result.hpp"
#include <array>
#include <span>
namespace krinon::star2711b::resolved_detail {
constexpr std::size_t max_value_bytes = 32768, max_candidates = 11;
using ValueBuffer = std::array<std::byte, max_value_bytes>;
struct Resolved {
    CandidateSet candidates;
    SelectionResult selection;
    FilterDecision decision;
    // Fixed worker-owned buffers bound retained memory and provide reusable storage for each hit.
    std::array<AlignmentCandidate, max_candidates> spare;
    Resolved();
    void reset();
};
enum class EncodeReason { Success, Diagnostics, Limit, Invalid };
struct Encoded {
    std::size_t size = 0;
    EncodeReason reason = EncodeReason::Invalid;
    std::size_t candidates = 0;
};
Encoded encode(const CandidateSet &, const SelectionResult &, const FilterDecision &,
               std::span<std::byte>);
bool decode(std::span<const std::byte>, Resolved &);
// Field-by-field oracle, independent of the codec and SAM text serialization.
} // namespace krinon::star2711b::resolved_detail
