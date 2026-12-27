#pragma once
#include "../reference/genome.hpp"
#include "config.hpp"
#include "interface.hpp"
namespace krinon::star2711b {
// Inspect binding metadata before searching or selecting a fast path.
const GenomeReferenceData *nativeByteReference(const ISeedFinder &) noexcept;
const SeedConfig *nativeByteSeedConfig(const ISeedFinder &) noexcept;
} // namespace krinon::star2711b
