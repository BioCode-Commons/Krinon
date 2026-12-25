#pragma once

#include "byte_seed_suffix.hpp"

namespace krinon::star2711b::detail {

// Only for canonical queries with a verified prefix and a fully sorted SA.
// Complement the query so a separator always mismatches on either strand.
template<class Query>
inline std::uint64_t extendShared(const Query& query, ByteSeedSuffix text,
                                  std::uint64_t matched) noexcept {
    const unsigned complement = 3u * unsigned(text.reverse);
    const auto* p = text.address(matched);
    const auto step = text.reverse ? -1 : 1;
    while (matched < query.size() && *p == (unsigned(query[matched]) ^ complement)) {
        p += step;
        ++matched;
    }
    return matched;
}

} // namespace krinon::star2711b::detail
