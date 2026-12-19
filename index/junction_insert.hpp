#pragma once

#include "suffix_array_index.hpp"

namespace krinon::star2711b::detail {

// Merge suffixes from appended chromosomes and new splice junctions. The
// persisted base index remains immutable. Existing junction sequences must be preserved.
SearchIndexLease insertJunctions(const SuffixArrayIndex&, const GenomeReferenceData&,
    std::shared_ptr<const GenomeReferenceData>, IndexGeneration, unsigned threads);

} // namespace krinon::star2711b::detail
