#pragma once

#include "suffix_array_index.hpp"

namespace krinon::star2711b::detail {

// Merge only new synthetic suffixes, keeping the base genome and its
// persisted index immutable. Existing junction sequences must be preserved.
SearchIndexLease insertJunctions(const SuffixArrayIndex&, const GenomeReferenceData&,
    std::shared_ptr<const GenomeReferenceData>, IndexGeneration, unsigned threads);

} // namespace krinon::star2711b::detail
