#pragma once

#include "krinon_extension.hpp"

namespace krinon::star2711b {

// These in-memory tables belong to the exact SA and reference used to build them. Their lifetime
// ends with the run.
class JunctionSearchTables {
public:
    static SearchIndexBundle build(SearchIndexLease,ReferenceLease,unsigned threads);
};

} // namespace krinon::star2711b
