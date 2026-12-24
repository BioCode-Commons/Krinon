#pragma once

#include "../index/deep.hpp"
#include "../index/lanes.hpp"
#include "../index/packed_suffix_array.hpp"

#include <algorithm>
#include <span>
#include <stdexcept>
#include <vector>

namespace krinon::star2711b::seed_index {

// One worker owns the variable-size scratch space. The three input views
// are shared read-only. The physical sequence includes strand separators.
class RowBuilder {
    using Byte = std::uint8_t;
    const PackedSuffixArray& sa;
    std::span<const Byte> text, lcp;
    std::vector<std::uint16_t> boundaries;

    std::uint64_t position(std::uint64_t rank, unsigned need) const {
        const auto pos = sa[rank];
        if (pos >= text.size() || need >= text.size() - pos)
            throw std::runtime_error("suffix outside physical sequence");
        return pos;
    }

    // A terminal symbol sorts after every canonical completion. Filling the
    // remaining digits with T gives a monotone, possibly ambiguous key.
    std::uint16_t key(std::uint64_t rank) const {
        const auto p = position(rank, lanes::k + lanes::tail - 1) + lanes::k;
        unsigned value = 0;
        for (unsigned i = 0; i < lanes::tail; ++i) {
            const auto base = text[p + i];
            if (base >= 4) {
                const auto remaining = 2 * (lanes::tail - i);
                return (value << remaining) | ((1u << remaining) - 1);
            }
            value = (value << 2) | base;
        }
        return value;
    }

    // At each boundary encode the first unequal binary digit. A terminal
    // at the minimum LCP must win over both digits of the same base, since
    // the entire interval then needs ordinary binary search.
    void prepare(std::uint64_t start, unsigned n) {
        boundaries.resize(n);
        for (unsigned i = 1; i < n; ++i) {
            const unsigned common = lcp[start + i];
            if (common == 255) {
                boundaries[i] = 4 * 255;
                continue;
            }
            const auto a = text[position(start + i - 1, common) + common];
            const auto b = text[position(start + i, common) + common];
            if (common < lanes::k || (a < 4 && b < 4 && a >= b))
                throw std::runtime_error("invalid suffix order or LCP");
            boundaries[i] = 4 * common + ((a < 4 && b < 4) ? 1 + ((a ^ b) < 2) : 0);
        }
    }

    struct Range { unsigned begin, n; };
    struct Split { unsigned bit, left; };
    Split divide(Range x) const {
        const auto* p = boundaries.data() + x.begin;
        const auto* m = std::min_element(p + 1, p + x.n);
        if (*m == 4 * 255) return {deep::saturated, 0};
        if (*m % 4 == 0) return {deep::terminal, 0};
        return {unsigned(*m / 4 * 2 + *m % 4 - 1), unsigned(m - p)};
    }

    void smallTree(Range x, std::uint16_t* out) {
        if (x.n < 2) return;
        const auto [bit, left] = divide(x);
        out[0] = bit | (left << 9);
        if (!left) return;
        smallTree({x.begin, left}, out + 1);
        smallTree({x.begin + left, x.n - left}, out + left);
    }

    struct Node {
        Range x;
        unsigned children = 0, bit = 0;
        bool done = false;
    };
    struct Task { Range x; unsigned slot; };
    std::vector<Task> queue;
    unsigned preorder(const Node* nodes, unsigned i, deep::Block& block,
                      Range* exits, unsigned& used) {
        const auto& t = nodes[i];
        if (!t.children) {
            exits[used++] = t.x;
            return 0;
        }
        auto& value = block.splits[block.size++];
        const unsigned l = preorder(nodes, t.children, block, exits, used);
        value = t.bit | (nodes[t.children].x.n << 9) | (l << 28);
        return 1 + l + preorder(nodes, t.children + 1, block, exits, used);
    }

    // Expand the widest remaining subtree first. Each block stores up to
    // five branch decisions. Its child blocks are assigned in exit order.
    void tree(Byte* row, std::uint16_t* out, unsigned base, unsigned n) {
        queue.clear();
        queue.push_back({{0, n}, 0});
        const auto maxBlocks = deep::extraBlocks(n);
        for (unsigned t = 0; t < queue.size(); ++t) {
            const Task task = queue[t];
            Node nodes[2 * deep::width + 1]{};
            nodes[0].x = task.x;
            unsigned used = 1;
            while (used < std::size(nodes)) {
                unsigned best = 0, width = 1;
                for (unsigned j = 0; j < used; ++j) {
                    if (!nodes[j].done && nodes[j].x.n > width) {
                        best = j;
                        width = nodes[j].x.n;
                    }
                }
                if (width == 1) break;
                auto& item = nodes[best];
                item.done = true;
                const auto [bit, left] = divide(item.x);
                if (!left) continue;
                item.bit = bit;
                item.children = used;
                nodes[used++].x = {item.x.begin, left};
                nodes[used++].x = {item.x.begin + left, item.x.n - left};
            }
            deep::Block block{};
            block.tag = deep::tag;
            block.base = base;
            Range exits[deep::width + 1];
            unsigned exitCount = 0;
            preorder(nodes, 0, block, exits, exitCount);
            block.children = base + n + (queue.size() - 1) * deep::blockWords;
            for (unsigned j = 0; j < exitCount; ++j) {
                const auto x = exits[j];
                if (x.n <= deep::small) {
                    smallTree(x, out + x.begin);
                } else if (queue.size() <= maxBlocks && divide(x).left) {
                    block.mask |= 1u << j;
                    const unsigned slot = n + (queue.size() - 1) * deep::blockWords;
                    queue.push_back({x, slot});
                }
            }
            if (!t) std::memcpy(row, &block, sizeof(block));
            else std::memcpy(out + task.slot, &block, sizeof(block));
        }
    }

public:
    RowBuilder(const PackedSuffixArray& suffixes, std::span<const Byte> genome,
               std::span<const Byte> common) : sa(suffixes), text(genome), lcp(common) {}

    void shortRow(Byte* row, std::uint64_t begin, unsigned n) const {
        const unsigned used = std::min(n, lanes::capacity);
        std::uint16_t keys[lanes::capacity]{};
        for (unsigned j = 0; j < used; ++j) {
            keys[j] = key(begin + (n <= lanes::capacity ? j : lanes::offset(j, n)));
            if (j && keys[j] < keys[j-1]) throw std::runtime_error("unsorted short keys");
        }
        std::memcpy(row, keys, sizeof(keys));
    }

    void deepRow(Byte* row, std::uint64_t begin, unsigned n, std::uint16_t* out, unsigned base) {
        prepare(begin, n);
        std::fill_n(out, deep::words(n), 0);
        tree(row, out, base, n);
    }
};

} // namespace krinon::star2711b::seed_index
