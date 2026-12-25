#include "../../tools/layer_row.hpp"
#include "../../seed_search/layer_bounds.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

using namespace krinon::star2711b;
using Tail = std::array<std::uint8_t,6>;

static unsigned common(const Tail& a, const Tail& b, unsigned limit, unsigned start = 0) {
    while (start < limit && a[start] < 4 && a[start] == b[start]) ++start;
    return start;
}

static void check(std::vector<Tail> data, unsigned mode) {
    const unsigned n = data.size();
    std::sort(data.begin(), data.end());
    std::array<std::uint8_t,lanes::rowBytes> row;
    row.fill(255);
    layer::encode(row.data(), n, [&](unsigned i) { return data[i].data(); });
    const bool hasShort = std::any_of(data.begin(), data.end(), [](const Tail& t) {
        return *std::max_element(t.begin(), t.begin()+4) >= 4;
    });
    const unsigned depth = n >= 64 || hasShort ? 3 : 4;
    if ((row.back() >> 7) != (depth == 3)) throw std::runtime_error("wrong row flag");
    std::vector<std::uint8_t> lcp(n);
    for (unsigned i = 1; i < n; ++i)
        lcp[i] = lanes::k + common(data[i-1], data[i], 6);
    for (unsigned length = 1; length <= 6; ++length) {
        for (unsigned k = 0; k < 256; ++k) {
            const Tail q{std::uint8_t(k >> 6), std::uint8_t((k >> 4) & 3),
                         std::uint8_t((k >> 2) & 3), std::uint8_t(k & 3),
                         std::uint8_t((k + mode) & 3), std::uint8_t((k + n) & 3)};
            const auto fail = [&] {
                std::cerr << "n=" << n << " mode=" << mode << " key=" << k
                          << " length=" << length << '\n';
                throw std::runtime_error("layer interval mismatch");
            };
            const auto compare = [&](unsigned first, unsigned end, unsigned matched, unsigned limit) {
                unsigned left = 0, right = 0, best = 0;
                for (unsigned i = 0; i < n; ++i) {
                    const auto m = common(data[i], q, limit);
                    if (m > best) {
                        best = m;
                        left = i;
                    }
                    if (m == best) right = i+1;
                }
                if (first != left || end != right || matched != best) fail();
            };
            const unsigned key = k & (255u << (8 - 2*std::min(4u, length)));
            const auto hit = layer::lookup(row.data(), n, key, length);
            compare(hit.first, hit.end, hit.matched, std::min(depth, length));
            if (hit.complete != (hit.matched == length || hit.matched < depth)) fail();
            if (!hit.complete) {
                const auto result = layer::scan(hit.end - hit.first, lanes::k + hit.matched,
                    lanes::k + length, lcp.data() + hit.first, [&](unsigned i, unsigned from) {
                        return lanes::k + common(data[hit.first+i], q, length, from - lanes::k);
                    });
                compare(hit.first + result.first, hit.first + result.end,
                        result.matched - lanes::k, length);
            }
        }
    }
}

int main() {
    static_assert(layer::group(16) == 0 && layer::group(17) == 1 && layer::group(31) == 1 &&
                  layer::group(32) == 2 && layer::group(63) == 2 && layer::group(64) == 4 &&
                  layer::group(128) == 4 && layer::group(129) == 0);
    std::mt19937 random(123);
    for (unsigned n = 17; n <= 128; ++n) {
        for (unsigned mode = 0; mode < 6; ++mode) {
            std::vector<Tail> data(n);
            for (unsigned i = 0; i < n; ++i) {
                auto& t = data[i];
                for (auto& base : t) base = random() % 4;
                if (mode == 1) t.fill(0);
                if (mode == 2) t.fill(3);
                if (mode == 3 && i % 3 == 0) t[i % 4] = 4 + i % 2;
                if (mode == 4) t[0] = t[1] = t[2] = 3;
                if (mode == 5 && i == n - 1) t[3] = 5;
            }
            check(std::move(data), mode);
        }
    }
    std::cout << "layer intervals and extensions agree with direct comparisons\n";
}
