#pragma once
#include "sa_delivery.hpp"
#include <optional>
namespace krinon::star2711b {
enum class FullUniqueReason : unsigned {
    Unsupported,
    ReadShape,
    Length,
    Split,
    NoQuery,
    Partial,
    Multiple,
    Gap,
    Synthetic,
    Chromosome,
    Eligible,
    Count
};
const char *fullUniqueReasonName(FullUniqueReason) noexcept;
struct FullUniqueHit {
    std::uint64_t rank{}, physical{}, length{};
    GenomeOffset genome_start{};
    ChromosomeId chromosome{};
    Orientation orientation{};
};
struct FullUniqueProbe {
    FullUniqueReason reason = FullUniqueReason::Unsupported;
    std::optional<FullUniqueHit> hit;
};
FullUniqueReason fullUniqueReadGuard(const MappingRead &, const SeedConfig &) noexcept;
FullUniqueReason projectFullUnique(const GenomeReferenceData &, std::uint64_t physical,
                                   std::uint64_t length, FullUniqueHit &) noexcept;
const GenomeReferenceData *nativeByteReference(const ISeedFinder &) noexcept;
const SeedConfig *nativeByteSeedConfig(const ISeedFinder &) noexcept;
bool isNativeByteSuffixSeedFinder(const ISeedFinder &) noexcept;
Status findFullUnique(const ISeedFinder &, const MappingRead &, StageWorkspace &, SeedBatch &,
                      FullUniqueProbe &);
} // namespace krinon::star2711b
