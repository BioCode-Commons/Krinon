#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>

namespace krinon::star2711b::detail {

inline std::pair<std::size_t,std::size_t> genomeAdviceRange(
    std::uintptr_t begin, std::uint64_t bytes, std::uintptr_t page) noexcept {
    if (page==0 || bytes==0 || bytes>std::numeric_limits<std::size_t>::max() ||
        bytes>std::numeric_limits<std::uintptr_t>::max()-begin) return {};
    const auto remainder=begin%page;
    const auto offset=remainder==0 ? 0 : page-remainder;
    if (offset>=bytes) return {};
    const auto length=((bytes-offset)/page)*page;
    return length==0 ? std::pair<std::size_t,std::size_t>{} :
        std::pair<std::size_t,std::size_t>{offset,length};
}

} // namespace krinon::star2711b::detail
