#pragma once
#include "../reference/genome.hpp"
#include "config.hpp"
#include "interface.hpp"
namespace krinon::star2711b {
// Inspect the concrete binding without issuing a search or enabling early return.
const GenomeReferenceData *nativeByteReference(const ISeedFinder &) noexcept;
const SeedConfig *nativeByteSeedConfig(const ISeedFinder &) noexcept;
} // namespace krinon::star2711b
