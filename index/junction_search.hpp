#pragma once

#include "krinon_extension.hpp"

namespace krinon::star2711b {

// The in-memory tables are consumed with the exact SA and reference
// used to build them. They are never published as a disk extension.
class JunctionSearchTables {
public:
    static SearchIndexBundle build(SearchIndexLease,ReferenceLease,unsigned threads);
};

} // namespace krinon::star2711b
