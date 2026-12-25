#include "../../common/types.hpp"
#include "../../seed_search/shared_seed_compare.hpp"

#include <array>
#include <iostream>
#include <span>
#include <stdexcept>
#include <vector>

namespace {
using namespace krinon::star2711b;
using Byte = std::uint8_t;

void check(bool ok, const char* error) {
    if (!ok) throw std::runtime_error(error);
}

void compare(detail::ByteSeedSuffix text, const Byte* physical, unsigned length) {
    std::array<BaseCode, 320> query{};
    unsigned common = 0;
    while (common < length && physical[common] < 4) {
        query[common] = BaseCode(physical[common]);
        ++common;
    }
    const auto q = std::span<const BaseCode>(query).first(length);
    for (unsigned stop : {0u, 1u, 13u, 14u, 15u, 16u, 17u, 21u, 22u, 30u, 31u, 32u,
                          47u, 63u, 64u, 127u, 254u, 255u, 256u, common}) {
        if (stop > common) continue;
        if (stop < common) query[stop] = BaseCode(unsigned(query[stop]) ^ 1);
        for (unsigned skip : {0u, 14u, 22u, 255u, stop / 2, stop}) {
            if (skip > stop) continue;
            check(detail::extendShared(q, text, skip) == stop, "wrong scalar match");
        }
        if (stop < length)
            check(text[stop] == physical[stop], "wrong mismatch symbol");
        if (stop < common) query[stop] = BaseCode(unsigned(query[stop]) ^ 1);
    }
}

void fixture(unsigned ordinary, unsigned synthetic) {
    // As in GenomeReferenceData only the external ends have 20 guard
    // bytes. A single padding byte separates ordinary and synthetic.
    std::vector<Byte> storage(20 + ordinary + synthetic + 20, 5);
    auto* bases = storage.data() + 20;
    for (unsigned i = 0; i < ordinary + synthetic; ++i)
        bases[i] = (i ^ (i >> 3)) & 3;
    bases[ordinary - 1] = 5;
    if (synthetic > 40) bases[ordinary + 18] = 4;
    if (synthetic > 64) bases[ordinary + 61] = 5;
    for (unsigned part : {0u, 1u}) {
        const auto* start = bases + (part ? ordinary : 0);
        const auto size = part ? synthetic : ordinary;
        std::vector<Byte> physical(2 * size + 40, 5);
        for (unsigned i = 0; i < size; ++i) {
            physical[i] = start[i];
            physical[2 * size + 19 - i] = start[i] < 4 ? start[i] ^ 3 : start[i];
        }
        for (unsigned p = 0; p < physical.size(); ++p) {
            const auto value = detail::sharedSeedSuffix(start, size, p);
            check(*value == physical[p], "wrong physical symbol or gap");
            if (physical[p] >= 4) continue;
            const auto rank = detail::sharedSeedSuffix<true>(start, size, p);
            check(rank.first == value.first && rank.reverse == value.reverse && rank.shared,
                  "wrong mapping for ranked suffix");
            for (unsigned length : {1u, 14u, 15u, 16u, 17u, 23u, 31u, 32u, 33u, 47u,
                                    63u, 64u, 95u, 150u, 254u, 255u, 256u, 320u})
                compare(rank, physical.data() + p, length);
        }
    }
}
} // namespace

int main() try {
    fixture(1, 0);
    fixture(2, 1);
    fixture(31, 17);
    fixture(327, 390);
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
