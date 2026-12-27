#pragma once

// Compatibility types for synthetic junction hits. The active projection code lives in
// sa_delivery.cpp.

#include <cstdint>
#include <optional>
#include "../index/native_index.hpp"

namespace krinon::star2711b {

namespace star_compat {
struct JunctionSeedSplit {
    JunctionId junction;
    GenomeOffset donor_start, acceptor_start;
    std::uint64_t donor_length, acceptor_length;
};
Result<std::optional<JunctionSeedSplit>> splitJunctionSeed(
    GenomeOffset synthetic_hit, std::uint64_t seed_length,
    const SyntheticJunctionLayout&, const JunctionDatabaseView&);
} // namespace star_compat

} // namespace krinon::star2711b
