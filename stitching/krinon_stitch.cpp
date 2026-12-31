#include "krinon_stitch.hpp"
#include "krinon_state.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <syncstream>
#include <unordered_map>

namespace krinon::star2711b {
namespace krinon_stitch {
namespace {

template<std::size_t capacity>
struct FinalPath {
    std::array<Segment, capacity> segments;
    Counts counts;
    unsigned blocks = 0;
    Score score = 0;
    std::uint64_t mapped = 0, genome_length = 0;
    std::array<std::uint64_t, 3> motif_counts{};
    unsigned motif_strand = 0;
    int mate = -1;
    bool spliced = false;
    std::vector<std::uint32_t> seeds; // legacy paired/oracle witness only
    std::uint64_t witness = absent;
};

using FinishedPath = FinalPath<block_capacity>;

// The first mate owns a chain of splice nodes for closed blocks. The overlap on mate two follows a
// subpath of this chain. Keep that mate's coordinates, lengths, motif annotations and scores in
// the segment history. Extending the outer ends preserves the first donor and the splice count.
struct SharedSplices {
    struct Node {
        std::uint64_t donor, acceptor;
        bool operator==(const Node&) const = default;
    };
    // First path [0, size), shared path [begin, begin + count).
    // The active branch owns nodes below size. A sibling only overwrites
    // the discarded suffix, so rollback needs just a copy of this cursor.
    struct Cursor {
        std::uint8_t size = 0, begin = 0, count = 0, second = 0;
    };
    static constexpr std::uint8_t pending = 255;
    Node nodes[block_capacity - 1];

    // An intron join leaves at least one base on each side. Moving its split shifts donor and
    // acceptor equally. Let join() handle short deletions and insertions separately.
    bool admits(Cursor cursor, const PathState& path, const WindowSeed& seed,
                const Geometry& relation, std::uint64_t intron_min) const {
        const auto next = cursor.begin + cursor.count;
        if (!cursor.second || next == cursor.size || relation.covered ||
            path.last.mate != static_cast<unsigned>(seed.mate)) return true;
        const auto gap = std::int64_t(relation.genome_gap) - relation.read_gap;
        if (gap <= 0 || std::uint64_t(gap) < intron_min) return true;
        const auto upper = path.genome_end + (seed.read_start.value + seed.length - 1 - path.read_end);
        const auto fits = [&](const Node& n) {
            return n.donor > path.last.genome && n.donor <= upper &&
                   n.acceptor - n.donor == std::uint64_t(gap);
        };
        if (cursor.begin != pending) return fits(nodes[next]);
        // The first split could skip every node only beyond the last
        // acceptor. On equality the last node still has to match.
        if (upper > nodes[cursor.size - 1].acceptor) return true;
        return std::any_of(nodes, nodes + cursor.size, fits);
    }

    bool close(Cursor& path, const Segment& before, const Segment& after, unsigned after_index) {
        const auto code = before.following.code;
        const auto end = before.genome + before.length;
        if (code == -3) {
            // crossMate has already extended both inner ends.
            path.second = after_index;
            path.begin = path.size && end > after.genome ? pending : path.size;
            return true;
        }
        if (!path.second) {
            if (code >= 0) nodes[path.size++] = {end, after.genome};
            return true;
        }
        if (path.begin == pending) {
            // Only now is the first block on this mate closed, even when
            // this boundary is an indel. Intra-mate starts are increasing,
            // so omitting indels from the chain preserves the strict test.
            path.begin = 0;
            while (path.begin < path.size && nodes[path.begin].acceptor < end) ++path.begin;
        }
        const auto next = path.begin + path.count;
        if (code < 0 || next == path.size) return true;
        if (nodes[next] != Node{end, after.genome}) return false;
        ++path.count; // The second path shares this node.
        return true;
    }
};

template<bool simple = false>
bool checkBlocks(FinishedPath&, const TransitionEngine&, unsigned second);

Score scoreWithSpan(Score score, std::uint64_t span, double scale) {
    if (scale != 0) {
        score += int(std::ceil(std::log2(double(span)) * scale - 0.5));
        score = std::max(0, score);
    }
    return score;
}

bool protrudes(const TransitionEngine& engine, const Segment& first, const Segment& before,
               const Segment& after, const Segment& last) {
    return first.genome > after.genome + first.read + engine.settings.protrusion ||
        before.genome + before.length > last.genome + engine.read.budget.legacy_Lread -
            last.read + engine.settings.protrusion;
}

template<bool exhaustive = false, std::size_t capacity>
bool finish(const PathState& path, TransitionEngine& engine, FinalPath<capacity>& result, unsigned second = 0) {
    const auto& config = engine.settings.common;
    const auto length = engine.read.budget.legacy_Lread;
    if (path.read_end == 0) return false;
    result = FinalPath<capacity>{};
    result.blocks = capacity == 1 ? 1 : path.blocks;
    result.counts = path.counts;
    result.score = path.score;
#ifdef KRINON_KEEP_FULL_BLOCK_CHECK
    constexpr bool simple = false;
#else
    constexpr bool simple = !exhaustive;
#endif
    const bool single = capacity == 1 || (simple && result.blocks == 1);
    if (single) result.segments[0] = path.last;
    else if constexpr (capacity > 1) engine.histories.unpack(path, result.segments);
    auto& first = result.segments[0];
    auto& last = result.segments[result.blocks - 1];
    auto read_end = path.read_end, genome_end = path.genome_end;
    const auto orientation = static_cast<unsigned>(engine.window.orientation);
    const auto original = orientation ^ engine.read.revert_strand;
    for (unsigned phase = 0; phase < 2; ++phase) {
        const bool left = (phase ^ original) == 0;
        if (left ? first.read == 0 : read_end >= length) continue;
        const auto mate = left ? first.mate : last.mate;
        const auto forced = engine.settings.force[mate][left ? orientation != mate : orientation == mate];
        const ExtensionKey key{left ? first.read - 1 : read_end + 1,
            left ? first.genome - 1 : genome_end + 1, left ? first.read : length - read_end - 1,
            read_end - first.read + 1, result.counts.mismatches, left ? -1 : 1, forced};
        // A singleton has one path. Its opposite extension directions require distinct lookups.
        const auto extension = capacity == 1 ? engine.extendUncached(key) : engine.extend(key);
        if (!extension.performed) continue;
        result.counts.matches += extension.matches;
        result.counts.mismatches += extension.mismatches;
        result.score += extension.score;
        if (left) {
            first.read -= extension.length;
            first.genome -= extension.length;
            first.length += extension.length;
        } else {
            read_end += extension.length;
            genome_end += extension.length;
            last.length += extension.length;
        }
    }
    const auto& chromosome = engine.reference.storage().metadata.chromosomes[engine.window.chromosome.value];
    if (!config.alignSoftClipAtReferenceEnds &&
        (last.genome + length - last.read > chromosome.start.value + chromosome.length ||
         first.genome < chromosome.start.value + first.read)) return false;
    result.genome_length = genome_end + 1 - first.genome;
    if (single) {
        result.mapped = first.length;
        result.mate = first.mate;
    } else if constexpr (capacity > 1) {
        // The mate gap separates the histories of the two mates.
        if (simple && result.blocks == 2 && first.mate != last.mate &&
            first.following.code == -3 && !first.following.annotation) {
            if (last.genome + last.length <= first.genome ||
                (first.genome + first.length > last.genome &&
                 protrudes(engine, first, first, last, last))) return false;
            result.mapped = first.length + last.length;
        } else if (!checkBlocks<simple>(result, engine, second)) return false;
    }
    result.score = scoreWithSpan(result.score, last.genome + last.length - first.genome,
                                 engine.settings.score.scoreGenomicLengthLog2scale);
    return true;
}

template<bool simple>
bool checkBlocks(FinishedPath& result, const TransitionEngine& engine, unsigned second) {
    const auto& config = engine.settings.common;
    const auto& first = result.segments[0];
    const auto& last = result.segments[result.blocks - 1];
    for (unsigned i = 0; i < result.blocks; ++i) result.mapped += result.segments[i].length;
    for (unsigned i = 0; i + 1 < result.blocks; ++i) {
        const auto& current = result.segments[i];
        const auto& next = result.segments[i + 1];
        const auto& boundary = current.following;
        if (boundary.code < 0) continue;
        if (!boundary.annotation && config.novel &&
            !config.novel->allows(current.genome+current.length,next.genome)) return false;
        if (boundary.annotation == 1) {
            const bool check_left = i == 0 || result.segments[i - 1].following.code == -3 ||
                (result.segments[i - 1].following.annotation == 0 && result.segments[i - 1].following.code >= 0);
            const bool check_right = i + 2 == result.blocks || next.following.code == -3 ||
                (next.following.annotation == 0 && next.following.code >= 0);
            if ((check_left && current.length < config.alignSJDBoverhangMin) ||
                (check_right && next.length < config.alignSJDBoverhangMin)) return false;
        } else if (current.length < config.alignSJoverhangMin + boundary.left ||
                   next.length < config.alignSJoverhangMin + boundary.right) return false;
        ++result.motif_counts[boundary.strand];
        result.spliced = true;
        if (boundary.code == 0 && (config.outFilterIntronMotifs == "RemoveNoncanonical" ||
            (config.outFilterIntronMotifs == "RemoveNoncanonicalUnannotated" && boundary.annotation == 0))) return false;
    }
    if (result.blocks > 1 && result.segments[result.blocks - 2].following.annotation == 1 &&
        last.length < config.alignSJDBoverhangMin) return false;
    if (result.motif_counts[1] && result.motif_counts[2]) {
        if (config.outFilterIntronStrands == "RemoveInconsistentStrands") return false;
    } else if (result.motif_counts[1]) result.motif_strand = 1;
    else if (result.motif_counts[2]) result.motif_strand = 2;
    if (result.spliced && result.motif_strand == 0 && config.outSAMstrandField == "intronMotif") return false;
    std::uint64_t mate_length = 0;
    unsigned mate_junctions = 0;
    for (unsigned i = 0; i < result.blocks; ++i) {
        const auto& segment = result.segments[i];
        mate_length += segment.length;
        if (i + 1 == result.blocks || segment.following.code == -3) {
            if (mate_junctions && (mate_length < config.alignSplicedMateMapLmin ||
                mate_length < std::uint64_t(config.alignSplicedMateMapLminOverLmate * engine.read.mates[segment.mate].clipped_length)))
                return false;
            mate_length = 0;
            mate_junctions = 0;
        } else mate_junctions += segment.following.code >= 0;
    }
    if (first.mate == last.mate) result.mate = first.mate;
    else {
        if (last.genome + last.length <= first.genome) return false;
        const bool shared = second != 0;
        if (!shared) {
            second = 1;
            while (result.segments[second - 1].following.code != -3) ++second;
        }
        const auto& before = result.segments[second - 1];
        const auto& after = result.segments[second];
        if (before.genome + before.length > after.genome) {
            if (protrudes(engine, first, before, after, last)) return false;
            if (shared || (simple && (second == 1 || second + 1 == result.blocks || !result.spliced))) return true;
            unsigned a = 1, b = second + 1;
            while (a < second && result.segments[a].genome < after.genome + after.length) ++a;
            while (a < second && b < result.blocks) {
                if (result.segments[a - 1].following.code < 0) { ++a; continue; }
                if (result.segments[b - 1].following.code < 0) { ++b; continue; }
                if (result.segments[a].genome != result.segments[b].genome ||
                    result.segments[a - 1].genome + result.segments[a - 1].length !=
                    result.segments[b - 1].genome + result.segments[b - 1].length) return false;
                ++a;
                ++b;
            }
        }
    }
    return true;
}

std::uint64_t overlap(const FinishedPath& a, const FinishedPath& b) {
    unsigned left = 0, right = 0;
    std::uint64_t total = 0;
    while (left < a.blocks && right < b.blocks) {
        const auto& x = a.segments[left];
        const auto& y = b.segments[right];
        const auto x_end = x.read + x.length, y_end = y.read + y.length;
        if (x.read >= y_end) { ++right; continue; }
        if (y.read >= x_end) { ++left; continue; }
        if (x.genome - x.read == y.genome - y.read)
            total += std::min(x_end, y_end) - std::max(x.read, y.read);
        left += y_end >= x_end;
        right += x_end >= y_end;
    }
    return total;
}

// STAR visits the longer of two chains with a common prefix first. Compare their seed histories
// directly to reproduce that order.
bool legacyBefore(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b) {
    const auto count = std::min(a.size(), b.size());
    for (std::size_t i = 0; i < count; ++i)
        if (a[i] != b[i]) return a[i] < b[i];
    return a.size() > b.size();
}

// Set to false to use the original longest-coverage rule for single reads.
constexpr bool single_ordered_ties = true;

// Entries [0, used) identify active paths in score order. The rest identify reusable slots.
// Reorder slot IDs to keep each array of up to twenty alignment blocks in place.
class ChimericOrder {
    struct Entry {
        std::uint64_t diagonals;
        std::size_t slot;
    };
    std::vector<Entry> entries;
    std::size_t used = 0;
public:
    std::size_t size() const { return used; }
    std::size_t slot(std::size_t i) const { return entries[i].slot; }
    void reset() {
        used = 0;
        entries.clear();
    }
    void retain(FinishedPath&& candidate, WorkVector<FinishedPath>& storage, std::size_t maximum) {
        // Check each aligned base on its own reference diagonal. Hash collisions trigger extra
        // exact checks. Zero-length segments satisfy coverage trivially.
        std::uint64_t mask = 0;
        for (unsigned i = 0; i < candidate.blocks; ++i) {
            const auto& x = candidate.segments[i];
            if (x.length)
                mask |= 1ULL << (((x.genome - x.read) * 0x9e3779b97f4a7c15ULL) >> 58);
        }
        for (std::size_t i = 0; i < used;) {
            const auto key = entries[i];
            const auto match = key.diagonals & mask;
            if (match == key.diagonals || match == mask) {
                const auto& old = storage[key.slot];
                const auto shared = overlap(candidate, old);
                if (shared == candidate.mapped && candidate.score < old.score) return;
                if (shared == old.mapped) {
                    std::move(entries.begin() + i + 1, entries.begin() + used, entries.begin() + i);
                    entries[--used] = key;
                    continue;
                }
            }
            ++i;
        }
        const auto end = entries.begin() + used;
        const auto pos = std::upper_bound(entries.begin(), end, candidate,
            [&](const auto& c, const Entry& e) {
                const auto& old = storage[e.slot];
                return c.score > old.score || (c.score == old.score && c.genome_length < old.genome_length);
            }) - entries.begin();
        if (used == maximum) {
            if (std::size_t(pos) == used) return;
            --used;
        }
        if (used == entries.size()) {
            storage.push_back(std::move(candidate));
            entries.push_back({mask, used});
        } else {
            storage[entries[used].slot] = std::move(candidate);
        }
        const auto index = entries[used].slot;
        std::move_backward(entries.begin() + pos, entries.begin() + used, entries.begin() + used + 1);
        entries[pos] = {mask, index};
        ++used;
    }
};

class WindowResults {
public:
    using Order = bool (*)(void*, std::uint64_t, std::uint64_t);
    void preallocate(std::size_t count, void* context, Order order) {
        storage.freeze(count); order_context = context; witness_before = order;
    }
    bool before(const FinishedPath& a, const FinishedPath& b) const {
        if (direct_order) return a.witness < b.witness;
        return witness_before ? witness_before(order_context, a.witness, b.witness) : legacyBefore(a.seeds, b.seeds);
    }
    void reset(const TransitionEngine& engine, bool direct = false) {
        direct_order = direct;
        const auto n = engine.window.seeds.size();
        coverage_order = CoverageOrder::Ignore;
        if (!engine.settings.join_collinear_seeds && !engine.settings.common.chimeric &&
            engine.settings.common.outFilterMultimapScoreRange > 0 && n <= 64) {
            if (engine.read.mates.size() == 1) coverage_order = CoverageOrder::Check;
            // With two seeds there is at most one complete pair.
            else if (n >= 3) coverage_order = CoverageOrder::CheckPaired;
        }
        if (ranking) ranking->reset();
        maximum = engine.settings.common.alignTranscriptsPerWindowNmax;
        ordered_ties = engine.read.mates.size() == 1 ? single_ordered_ties : !engine.settings.join_collinear_seeds;
        storage.clear();
        best = std::numeric_limits<Score>::min();
    }
    void retain(FinishedPath candidate, Score range, std::array<Score, 2>& mate_scores) {
        best = std::max(best, candidate.score);
        if (candidate.mate >= 0) mate_scores[candidate.mate] = std::max(mate_scores[candidate.mate], candidate.score);
        const auto eligible = [&](const FinishedPath& path) {
            return std::int64_t(path.score) + range >= best ||
                (path.mate >= 0 && std::int64_t(path.score) + range >= mate_scores[path.mate]);
        };
        std::erase_if(storage, [&](const auto& old) { return !eligible(old); });
        if (!eligible(candidate)) return;
        const auto checking = [&] {
            return coverage_order == CoverageOrder::Check ||
                (coverage_order == CoverageOrder::CheckPaired && candidate.mate == -1);
        };
        bool dominated = false;
        for (const auto& old : storage) {
            // Different mate classes have different eligibility thresholds.
            // A paired dominator can leave the final score range while its
            // single-mate subset remains eligible. Defer that comparison.
            if (old.mate != candidate.mate) continue;
            const auto shared = overlap(candidate, old);
            // STAR can remove a higher-scoring subset when a later, lower-scoring
            // path covers it. Graph arrival order need not match the seed order.
            if (checking() && candidate.mapped != old.mapped) {
                const bool smaller = candidate.mapped < old.mapped;
                const auto& subset = smaller ? candidate : old;
                const auto& superset = smaller ? old : candidate;
                if (shared == subset.mapped && subset.score > superset.score && before(subset, superset))
                    coverage_order = CoverageOrder::Replay;
            }
            if (candidate.mapped != shared) continue;
            // STAR keeps an equally scoring subset visited after its superset.
            // Graph arrival order can differ, so compare the original seed chains.
            if (old.score > candidate.score ||
                (old.score == candidate.score && ((!ordered_ties && old.mapped > candidate.mapped) ||
                 !before(old, candidate)))) {
                // Even a discarded path may have removed an earlier subset.
                if (!checking()) return;
                dominated = true;
            }
        }
        if (dominated) return;
        std::erase_if(storage, [&](const auto& old) {
            if (old.mate != candidate.mate || old.score > candidate.score ||
                overlap(candidate, old) != old.mapped) return false;
            // For identical coverage the first pass already checked the order.
            return !ordered_ties || old.score < candidate.score || old.mapped == candidate.mapped ||
                before(old, candidate);
        });
        storage.push_back(std::move(candidate));
    }
    // STAR tests the head at arrival. A single-mate path can also qualify
    // against its own mate's running best. A complete pair has no such fallback.
    void retainInOrder(FinishedPath&& candidate, const StitchCommonConfig& config, Score* mate_best) {
        if (mate_best) *mate_best = std::max(*mate_best, candidate.score);
        if (ranking) return ranking->retain(std::move(candidate), storage, maximum);
        const Score head = storage.empty() ? 0 : storage.front().score;
        const Score threshold = mate_best ? std::min(head, *mate_best) : head;
        if (!config.chimeric && std::int64_t(candidate.score) + config.outFilterMultimapScoreRange <
            threshold) return;
        for (auto it = storage.begin(); it != storage.end();) {
            const auto shared = overlap(candidate, *it);
            if (shared == candidate.mapped && candidate.score < it->score) return;
            if (shared == it->mapped) it = storage.erase(it);
            else ++it;
        }
        // Place equal scores and spans after earlier ties. Release the last entry immediately so
        // later arrivals compete against retained paths alone.
        const auto position = std::find_if(storage.begin(), storage.end(), [&](const auto& old) {
            return candidate.score > old.score ||
                (candidate.score == old.score && candidate.genome_length < old.genome_length);
        });
        if (position == storage.end() && storage.size() == maximum) return;
        storage.insert(position, std::move(candidate));
        if (storage.size() > maximum) storage.pop_back();
    }
    void complete() {
        if (!storage.empty() && std::any_of(storage.begin(), storage.end(),
                [&](const auto& c) { return c.mate != storage.front().mate; })) {
            // Scores and mate thresholds are final. Mark coverage witnesses while their addresses
            // are stable, then compact the vector.
            std::vector<bool> dominated(storage.size(), false);
            for (std::size_t i = 0; i < storage.size(); ++i) {
                const auto& candidate = storage[i];
                for (std::size_t j = 0; j < storage.size() && !dominated[i]; ++j) {
                    const auto& other = storage[j];
                    if (other.mate == candidate.mate || other.score < candidate.score ||
                        overlap(candidate, other) != candidate.mapped) continue;
                    dominated[i] = other.score > candidate.score ||
                        (!ordered_ties && other.mapped > candidate.mapped) || before(candidate, other);
                }
            }
            std::size_t i = 0;
            std::erase_if(storage, [&](const auto&) { return dominated[i++]; });
        }
        std::sort(storage.begin(), storage.end(), [this](const auto& a, const auto& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.genome_length != b.genome_length) return a.genome_length < b.genome_length;
            return before(a, b);
        });
        if (storage.size() > maximum) storage.resize(maximum);
    }
    // The small-window oracle evaluates all finished paths as one batch, independently of graph
    // pruning and state merging.
    void reference(std::vector<FinishedPath> all, Score range, std::array<Score, 2>& mate_scores) {
        for (const auto& c : all) {
            best = std::max(best, c.score);
            if (c.mate >= 0) mate_scores[c.mate] = std::max(mate_scores[c.mate], c.score);
        }
        std::erase_if(all, [&](const auto& c) {
            return std::int64_t(c.score) + range < best &&
                !(c.mate >= 0 && std::int64_t(c.score) + range >= mate_scores[c.mate]);
        });
        for (std::size_t i = 0; i < all.size(); ++i) {
            bool dominated = false;
            for (std::size_t j = 0; j < all.size() && !dominated; ++j) {
                if (i == j || all[j].score < all[i].score || overlap(all[i], all[j]) != all[i].mapped) continue;
                dominated = all[j].score > all[i].score || (!ordered_ties && all[j].mapped > all[i].mapped) ||
                    legacyBefore(all[i].seeds, all[j].seeds);
            }
            if (!dominated) storage.push_back(all[i]);
        }
        complete();
    }
    void indexChimericPaths() { ranking.emplace(); }
    const FinishedPath& operator[](std::size_t position) const {
        return storage[ranking ? ranking->slot(position) : position];
    }
    bool needsReplay() const { return coverage_order == CoverageOrder::Replay; }
    Score bestScore() const { return best; }
    std::size_t capacity() const { return storage.capacity(); }
    std::size_t size() const { return ranking ? ranking->size() : storage.size(); }
private:
    std::size_t maximum = 0;
    Score best = 0;
    bool ordered_ties = false;
    bool direct_order = false;
    enum class CoverageOrder { Ignore, Check, CheckPaired, Replay };
    CoverageOrder coverage_order = CoverageOrder::Ignore;
    WorkVector<FinishedPath> storage;
    std::optional<ChimericOrder> ranking;
    void* order_context = nullptr;
    Order witness_before = nullptr;
};

class GraphWorkspace final : public StageWorkspace {
public:
    GraphWorkspace(std::string reference, Settings settings, std::string backend, bool sparse_single = false)
        : settings(std::move(settings)), sparse_single(sparse_single), identity_{std::move(backend), 2, std::move(reference)} {
        bound_applicable = scoreBoundApplicable(this->settings.score);
        positive_sj_bonus = std::max(0, this->settings.score.sjdbScore);
        const auto& common = this->settings.common;
        bound_window_limit = common.alignTranscriptsPerWindowNmax && common.alignTranscriptsPerReadNmax ?
            (common.alignTranscriptsPerReadNmax - 1) / common.alignTranscriptsPerWindowNmax : 0;
        const auto* diagnostic = std::getenv("KRINON_STITCH_GRAPH_STATS");
        diagnostics = diagnostic && std::string_view(diagnostic) == "1";
        extensions.collect_stats = transitions.collect_stats = diagnostics;
    }
    ~GraphWorkspace() override {
        if (diagnostics) std::osyncstream(std::cerr) << "stitch_graph windows=" << windows_seen
            << " se_bound_evaluated=" << se_bound_evaluated
            << " se_bound_skipped=" << se_bound_skipped
            << " se_bound_capacity_blocked=" << se_bound_capacity_blocked
            << " pairs=" << pairs_seen << " successful_edges=" << edges_seen
            << " expanded=" << expanded << " merged=" << merged << " finals=" << finals
            << " rejected_finals=" << rejected_finals << " peak_labels=" << peak_labels
            << " peak_edges=" << peak_edges << " build_ns=" << build_ns
            << " search_ns=" << search_ns - finish_ns << " finish_ns=" << finish_ns
            << " transition_cache_hits=" << transitions.hits << " transition_cache_misses=" << transitions.misses
            << " same_end_reuses=" << same_end_reuses
            << " normal_edge_reuses=" << normal_edge_reuses
            << " exception_requests=" << exception_requests << " exception_checks=" << exception_checks
            << " exception_cache_hits=" << exception_cache_hits << " exception_ns=" << exception_ns
            << " normal_budget_rejections=" << normal_budget_rejections
            << " extension_cache_hits=" << extensions.hits << " extension_cache_misses=" << extensions.misses << '\n';
    }
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override {}
    bool tracing() const { return diagnostics; }
    void recordSingleWindowBound(bool skipped) noexcept {
        if (!diagnostics) return;
        ++se_bound_evaluated;
        se_bound_skipped += skipped;
    }
    void recordSingleWindowCapacityBlock() noexcept {
        if (diagnostics) ++se_bound_capacity_blocked;
    }
    // Count increasing chains of right endpoints in reverse topological order. Relax sequence and
    // anchor constraints for an upper bound. Stop before exceeding the result pool or work limit.
    struct Successors {
        std::uint64_t mask[64];
        std::uint64_t starts = ~std::uint64_t{0}, finishes = ~std::uint64_t{0};
        bool filtered(const SeedLinks& links, std::size_t n, std::size_t limit) {
            starts = links.starts;
            finishes = links.finishes;
            std::copy_n(links.next, n, mask);
            return fits(n, limit);
        }
        bool fits(std::size_t n, std::size_t limit) const {
            unsigned paths[64], total = 0;
            for (auto i = n; i-- > 0;) {
                unsigned count = 1;
                for (auto bits = mask[i]; bits; bits &= bits - 1)
                    count += paths[std::countr_zero(bits)];
                total += count;
                if (total > limit) return false;
                paths[i] = count;
            }
            return true;
        }
        // Across mates the genome coordinate can move backwards. Within
        // one mate, join() rejects covered ends and (in short-read mode)
        // equal shifts. Clipping overlap moves both starts by the same amount.
        void buildPaired(const AlignmentWindow& window, bool allow_collinear) {
            const auto& seeds = window.seeds;
            std::uint64_t later[2]{}, read_end[64], genome_end[64];
            for (auto i = seeds.size(); i-- > 0;) {
                const auto mate = static_cast<unsigned>(seeds[i].mate);
                const auto r = read_end[i] = seeds[i].read_start.value + seeds[i].length;
                const auto g = genome_end[i] = seeds[i].genome_start.value + seeds[i].length;
                auto bits = later[mate ^ 1];
                for (auto same = later[mate]; same; same &= same - 1) {
                    const auto j = std::countr_zero(same);
                    const auto eligible = (r < read_end[j]) & (g < genome_end[j]) &
                        (allow_collinear | (read_end[j] - r != genome_end[j] - g));
                    bits |= std::uint64_t(eligible) << j;
                }
                later[mate] |= std::uint64_t{1} << i;
                mask[i] = bits;
            }
        }
        bool build(const AlignmentWindow& window, std::size_t limit) {
            const auto& seeds = window.seeds;
            if (seeds.size() > std::size(mask)) return false;
            std::uint64_t read_end[64], genome_end[64];
            unsigned paths[64], total = 0;
            for (auto i = seeds.size(); i-- > 0;) {
                const auto r = read_end[i] = seeds[i].read_start.value + seeds[i].length;
                const auto g = genome_end[i] = seeds[i].genome_start.value + seeds[i].length;
                std::uint64_t bits = 0;
                unsigned count = 1;
                for (auto j = i + 1; j < seeds.size(); ++j) {
                    const auto eligible = (r < read_end[j]) & (g < genome_end[j]);
                    bits |= std::uint64_t(eligible) << j;
                    count += eligible ? paths[j] : 0;
                }
                total += count;
                if (total > limit) return false;
                mask[i] = bits;
                paths[i] = count;
            }
            return true;
        }
    };
    static constexpr bool extend_single_seed = true; // false keeps the original direct walk
#ifdef KRINON_KEEP_PAIRED_GRAPH
    static constexpr bool direct_paired = false;
#else
    static constexpr bool direct_paired = true;
#endif
    static constexpr unsigned direct_seed_limit = 5;
    static constexpr unsigned direct_path_limit = 128;

#ifdef KRINON_KEEP_PAIRED_HISTORY
    static constexpr bool reuse_history = false;
#else
    static constexpr bool reuse_history = true;
#endif
    static constexpr unsigned paired_join_limit = reuse_history ? 65536 : 8192;
    static constexpr unsigned paired_result_limit = 8192;

    static bool shareSplices(const AlignmentWindow& window) {
#ifdef KRINON_KEEP_FINAL_SPLICE_SCAN
        return false;
#else
        // Seeds are in combined read order. Each mate needs two seeds
        // to contribute a splice, regardless of the window orientation.
        const auto& seeds = window.seeds;
        return seeds.size() >= 4 && seeds[1].mate != seeds[seeds.size() - 2].mate;
#endif
    }

    template<bool indexed, bool bounded = false, bool shared = false, bool in_order = false>
    bool solveDirect(TransitionEngine& engine, const Successors* successors,
                     const PairedPathBounds* bounds = nullptr, std::optional<Score> selected_best = {}) {
        histories.reset(false);
        extensions.reset();
        transitions.reset(bounded || in_order);
        results.reset(engine, true);
        const auto& seeds = engine.window.seeds;
        auto anchor = engine.window.last_anchor;
        if constexpr (in_order) if (anchor && *anchor >= seeds.size()) anchor.reset();
        FinishedPath finished;
        SharedSplices splices;
        std::uint64_t order = 0;
        unsigned attempts = 0;
        const bool selected_only = !in_order && selected_best.has_value();
        auto best = selected_best.value_or(std::numeric_limits<Score>::min());
        std::int64_t single_limit[2]{};
        if (selected_only) {
            // A single mate can earn each read base once, plus at most one
            // annotation reward per boundary. Include ties at the cutoff.
            const auto margin = std::int64_t(settings.common.outFilterMultimapScoreRange) +
                std::int64_t(positive_sj_bonus) * std::int64_t(std::min<std::size_t>(seeds.size(), block_capacity) - 1);
            for (unsigned mate = 0; mate < 2; ++mate)
                single_limit[mate] = std::int64_t(engine.read.mates[mate].clipped_length) + margin;
        }
        // Visiting children before the parent reproduces STAR's depth-first order. Use this
        // ordinal to break ties in place of a stored seed chain.
        const auto visit = [&](auto&& self, const PathState& path, SharedSplices::Cursor cursor) -> bool {
            const bool needs_anchor = anchor && !path.counts.anchors;
            const auto& last = seeds[path.last_seed];
            const auto follow = [&](std::uint32_t j) {
                const auto relation = geometry(last, seeds[j]);
                if constexpr (!indexed) if (relation.covered) return true;
#ifndef KRINON_KEEP_ALL_SPLICE_EDGES
                if constexpr (shared)
                    if (!splices.admits(cursor, path, seeds[j], relation, settings.common.alignIntronMin)) return true;
#endif
                // With history recycling the walk owns at most one chain,
                // regardless of the number of rejected or completed joins.
                // Restarting on the full graph at a fixed attempt count can
                // materialize millions of labels in each worker.
                if constexpr (bounded)
                    if ((!reuse_history || !selected_only) && ++attempts > paired_join_limit) return false;
                PathState joined;
                TailDomain domain;
                if (!engine.join(path, j, relation, joined, bounded || in_order ? nullptr : &domain)) return true;
                auto next = cursor;
                bool compatible = true;
                if constexpr (in_order)
                    compatible = std::int64_t(joined.score) - path.score > -1000000; // STAR dScore cutoff
                if constexpr (shared) {
                    if (joined.blocks != path.blocks)
                        compatible = splices.close(next, histories.closedBlock(joined), joined.last, path.blocks);
                }
                // A conflict between closed blocks persists for all descendants.
                // Even a rejected child must release its history node below.
                const bool complete = !compatible || self(self, joined, next);
                // A successful join appends exactly one history node iff
                // it opens a block. Finished candidates own their segments.
                // Keep at most block_capacity - 1 nodes on the active path.
                if (joined.blocks != path.blocks && (in_order || (bounded && reuse_history) || sparse_single))
                    histories.popDirect();
                return complete;
            };
            if constexpr (indexed) {
                auto bits = successors->mask[path.last_seed];
                if constexpr (bounded && PairedPathBounds::tight)
                    if (bounds) bits = bounds->viableSuccessors(path, bits, best);
                for (; bits; bits &= bits - 1) {
                    const auto j = static_cast<std::uint32_t>(std::countr_zero(bits));
                    if (needs_anchor && j > *anchor) break;
                    if constexpr (bounded)
                        if (bounds && bounds->discard<false>(path, j, best, mate_scores, selected_only)) continue;
                    if (!follow(j)) return false;
                }
            } else {
                for (auto j = path.last_seed + 1; j < seeds.size(); ++j) {
                    if (needs_anchor && j > *anchor) break;
                    follow(j);
                }
            }
            if (needs_anchor && *anchor > path.last_seed) return true;
            if constexpr (indexed) if (!((successors->finishes >> path.last_seed) & 1)) return true;
            // This suppresses only the single-mate result. Children that
            // cross the spacer have already been visited.
            if (selected_only && seeds[path.first_seed].mate == last.mate &&
                best > single_limit[path.last.mate]) return true;
            if constexpr (bounded)
                if (bounds && bounds->discard<true>(path, path.last_seed, best, mate_scores, selected_only)) return true;
            if (finish(path, engine, finished, shared ? cursor.second : 0)) {
                if constexpr (in_order) {
                    auto* mate_best = &mate_scores[0];
                    if (!sparse_single && !settings.common.chimeric)
                        mate_best = finished.mate == -1 ? nullptr : &mate_scores[finished.mate];
                    results.retainInOrder(std::move(finished), settings.common, mate_best);
                    return true;
                }
                finished.witness = order++;
                results.retain(std::move(finished), settings.common.outFilterMultimapScoreRange, mate_scores);
                best = std::max(best, results.bestScore());
                // Keep the independent limit on live result storage.
                if constexpr (bounded && reuse_history)
                    if (results.size() >= paired_result_limit) return false;
            }
            return true;
        };
        for (std::uint32_t i = 0; i < seeds.size(); ++i) {
            if constexpr (indexed) if (!((successors->starts >> i) & 1)) continue;
            // Seeds follow combined read order. A paired path must start before the last mate.
            if (selected_only && seeds[i].mate == seeds.back().mate &&
                best > single_limit[static_cast<unsigned>(seeds[i].mate)]) break;
            bool skip = false;
#ifndef KRINON_KEEP_ALL_PAIRED_ROOTS
            if constexpr (bounded && PairedPathBounds::tight) {
                if (selected_only && bounds) {
                    const auto required = std::int64_t(best) - bounds->range;
                    skip = required > 0 && bounds->points[i].arrival < required;
                }
            }
#endif
            // The last anchor ends the root loop even when its entire
            // subtree is below the cutoff.
            if (!skip && !visit(visit, initialPath(engine.window, i), {})) return false;
            if (anchor == i) break;
        }
        if constexpr (!in_order) results.complete();
        return true;
    }
    // Apply STAR's short-read checks for covered endpoints and equal diagonals. Keep every
    // remaining geometry for exhaustive search.
    void solveInOrder(TransitionEngine& engine) {
        const auto n = engine.window.seeds.size();
        if (n > direct_seed_limit && n <= 64) {
            Successors successors;
            successors.buildPaired(engine.window, false);
            solveDirect<true, false, false, true>(engine, &successors);
        } else {
            solveDirect<false, false, false, true>(engine, nullptr);
        }
    }
    bool canExtendSingleSeed(const AlignmentWindow& window) const {
        // Keep graph observation and unusual retention settings on the original path.
        return extend_single_seed && !diagnostics && window.seeds.size() == 1 &&
            (sparse_single ? !window.seeds.front().sjdb && window.seeds.front().mate == MateId::First : direct_paired) &&
            (!window.last_anchor || *window.last_anchor == 0) &&
            settings.common.alignTranscriptsPerWindowNmax != 0 &&
            settings.common.outFilterMultimapScoreRange >= 0;
    }
    void solve(TransitionEngine& engine, const SeedLinks* links = nullptr, std::optional<Score> selected_best = {}) {
        const auto saved = mate_scores;
        solveRanked(engine, links, selected_best);
        if (!results.needsReplay()) return;

        // Replay uses every seed, so count unfiltered chains even if the first
        // pass used score bounds. The smallest workspace fits all 31 paths of
        // five seeds. Larger windows must also fit the temporary insertion slot.
        if (engine.window.seeds.size() > direct_seed_limit) {
            Successors successors;
            if (!sparse_single) {
                // Paired storage grows on demand. Count all cross-mate edges,
                // including overlaps, and exclude collinear joins within mates.
                successors.buildPaired(engine.window, false);
                if (!successors.fits(engine.window.seeds.size(), direct_path_limit)) return;
                mate_scores = saved;
                solveDirect<true, false, false, true>(engine, &successors);
                return;
            }
            const auto limit = results.capacity() > settings.common.alignTranscriptsPerWindowNmax
                ? direct_path_limit : std::min<std::size_t>(direct_path_limit, results.capacity());
            if (!successors.build(engine.window, limit)) return;
        }
        mate_scores = saved;
        solveInOrder(engine);
    }
    void solveRanked(TransitionEngine& engine, const SeedLinks* links, std::optional<Score> selected_best) {
        // Small seed sets can be enumerated directly. On overflow restart from
        // the same mate scores, build successful joins, then propagate distinct
        // path states in seed order. Both paths apply the same retention rules.
        if (tryDirect(engine, links, selected_best)) return;

        const auto saved = mate_scores;
        try {
            solveGraph(engine, links);
        } catch (const WorkspaceCapacity&) {
            // Dense single-end windows can fill the graph before all paths have been scored.
            // Restart this window with the same seed restrictions and only the active chain.
            if (!sparse_single || engine.window.seeds.size() > initial.capacity()) throw;
            mate_scores = saved;
            if (links) {
                Successors successors;
                successors.starts = links->starts;
                successors.finishes = links->finishes;
                std::copy_n(links->next, engine.window.seeds.size(), successors.mask);
                solveDirect<true>(engine, &successors);
            } else {
                solveDirect<false>(engine, nullptr);
            }
        }
    }

    void solveGraph(TransitionEngine& engine, const SeedLinks* links) {
        using Clock = std::chrono::steady_clock;
        const auto started = diagnostics ? Clock::now() : Clock::time_point{};
        buildGraph(engine, links);
        const auto built = diagnostics ? Clock::now() : Clock::time_point{};
        const auto count = engine.window.seeds.size();
        if (count <= 2) finishSmallGraph(engine);
        else searchGraph(engine, links);
        results.complete();

        const auto edges = std::uint64_t(graph.exons.size() + graph.connectors.size());
        edges_seen += edges;
        peak_edges = std::max(peak_edges, edges);
        const auto labels = count <= 2 ? count + (sparse_single ? success_edges.size() : pairs.size())
                                       : states.size();
        peak_labels = std::max(peak_labels, std::uint64_t(labels));
        if (diagnostics) {
            using Nanoseconds = std::chrono::nanoseconds;
            build_ns += std::chrono::duration_cast<Nanoseconds>(built - started).count();
            const auto elapsed = std::chrono::duration_cast<Nanoseconds>(Clock::now() - built).count();
            search_ns += elapsed;
            if (count <= 2) finish_ns += elapsed;
        }
    }

private:
    bool tryDirect(TransitionEngine& engine, const SeedLinks* links, std::optional<Score> selected_best) {
        // At most 31 nonempty subsets fit even the smallest fixed workspace.
        if (!diagnostics && (sparse_single || direct_paired) && engine.window.seeds.size() <= direct_seed_limit) {
            if (!sparse_single && shareSplices(engine.window))
                solveDirect<false, false, true>(engine, nullptr, nullptr, selected_best);
            else
                solveDirect<false>(engine, nullptr, nullptr, selected_best);
            return true;
        }
        if (sparse_single && !diagnostics) {
            Successors successors;
            const auto limit = std::min<std::size_t>(direct_path_limit, results.capacity());
            if (links ? successors.filtered(*links, engine.window.seeds.size(), limit)
                      : successors.build(engine.window, limit)) {
                solveDirect<true>(engine, &successors);
                return true;
            }
        }
#ifndef KRINON_KEEP_PAIRED_LARGE_GRAPH
        if (direct_paired && !sparse_single && !diagnostics && engine.window.seeds.size() <= 64) {
            Successors successors;
            successors.buildPaired(engine.window, settings.join_collinear_seeds);
            // For final selection we can recycle path history and prune
            // against the score bound. Keep the graph restart for full
            // enumeration and for oversized result sets.
            const auto saved = mate_scores;
            const PairedPathBounds* bounds = nullptr;
#ifndef KRINON_KEEP_ALL_PAIRED_PATHS
            PairedPathBounds estimates;
            if (bound_applicable && settings.common.outFilterMultimapScoreRange >= 0 && engine.window.seeds.size() >= 8) {
                estimates.build(engine, successors.mask);
                bounds = &estimates;
                // A pair at the selection cutoff can be removed by a later
                // cover one score range below it. Relax only the incoming
                // bound for replayable windows. Local best scores still apply.
                const auto range = settings.common.outFilterMultimapScoreRange;
                const auto& seeds = engine.window.seeds;
                if (selected_best && *selected_best > range && range > 0 &&
                    !settings.join_collinear_seeds && !settings.common.chimeric &&
                    seeds.front().mate != seeds.back().mate && successors.fits(seeds.size(), direct_path_limit))
                    *selected_best -= range;
            }
#endif
            if (shareSplices(engine.window)
                ? solveDirect<true, true, true>(engine, &successors, bounds, selected_best)
                : solveDirect<true, true>(engine, &successors, bounds, selected_best)) return true;
            mate_scores = saved;
        }
#endif
        return false;
    }

    // Reset the reusable adjacency storage and evaluate each permitted seed
    // pair once. Single-end edges also carry the tail lengths for which that
    // precomputed transition remains valid.
    void buildGraph(TransitionEngine& engine, const SeedLinks* links) {
        const auto& seeds = engine.window.seeds;
        const auto count = seeds.size();
        histories.reset(); extensions.reset(); transitions.reset(); graph.reset();
        states.clear(); intern.clear(); pairs.clear();
        if (sparse_single) {
            end_heads.assign(count, absent); end_tails.assign(count, absent);
            ++label_generation;
        } else {
            at_end.resize(count);
            for (auto& bucket : at_end) bucket.clear();
        }
        initial.clear(); initial.reserve(count);
        initial_edges.clear(); initial_edges.reserve(count);
        if (sparse_single) {
            success_edges.clear(); deferred_pairs.clear(); exceptional_edges.clear();
            success_begin.resize(count + 1); deferred_begin.resize(count + 1);
            previous_same_end.assign(count, absent);
        } else relations.resize(count * count);
        results.reset(engine);
        ++windows_seen;
        for (std::uint32_t i = 0; i < count; ++i) {
            initial.push_back(initialPath(engine.window, i));
            initial_edges.push_back(graph.seed(initial.back()));
        }
        // Treat geometries as possible joins. Create an edge after a successful join and retry
        // context-dependent failures for longer tails.
        for (std::uint32_t i = 0; i < count; ++i) {
            if (sparse_single) {
                success_begin[i] = success_edges.size();
                deferred_begin[i] = deferred_pairs.size();
            }
            auto previous = sparse_single ? previous_same_end[i] : absent;
            while (previous != absent && initial[previous].last.junction != initial[i].last.junction)
                previous = previous_same_end[previous];
            auto reuse = previous == absent ? 0 : success_begin[previous];
            const auto reuse_end = previous == absent ? 0 : success_begin[previous + 1];
            for (std::uint32_t j = i + 1; j < count; ++j) {
                const auto index = std::size_t(i) * count + j;
                if (links && !((links->next[i] >> j) & 1)) continue;
                const auto relation = geometry(seeds[i], seeds[j]);
                if (!sparse_single) relations[index] = relation;
                ++pairs_seen;
                if (sparse_single && relation.covered) {
                    if (graph.exons[initial_edges[i]].to == graph.exons[initial_edges[j]].to)
                        previous_same_end[j] = i;
                    continue;
                }
                if (previous != absent) {
                    while (reuse < reuse_end && success_edges[reuse].target < j) ++reuse;
                    if (reuse < reuse_end && success_edges[reuse].target == j &&
                        success_edges[reuse].domain.contains(initial[i].last.length)) {
                        const auto cached = success_edges[reuse];
                        const auto step = graph.rebase(initial[i], initial[previous].last.length,
                                                       cached.step, initial_edges[i]);
                        success_edges.push_back({j, relation, step, cached.domain, cached.mismatch_delta});
                        ++same_end_reuses;
                        continue;
                    }
                }
                PathState next;
                TailDomain domain;
                if (!engine.join(initial[i], j, relation, next, sparse_single && count > 2 ? &domain : nullptr)) {
                    // Tail length can change the splice or deletion decision. Revisit these
                    // geometries with the actual tail and traverse successful joins.
                    const auto maximum_tail = std::min(initial[i].read_end, initial[i].genome_end) + 1;
                    if (sparse_single && !relation.covered &&
                        (domain.minimum > 1 || domain.maximum < maximum_tail))
                        deferred_pairs.push_back({j, relation, domain});
                    continue;
                }
                const auto step = graph.record(initial[i], next, initial_edges[i], seeds[j], histories, initial_edges[j]);
                if (sparse_single) success_edges.push_back({j, relation, step, domain, next.counts.mismatches});
                else pairs.emplace(index, step);
            }
        }
        if (sparse_single) {
            success_begin[count] = success_edges.size();
            deferred_begin[count] = deferred_pairs.size();
        }
    }

    // With two seeds, visit the pair before either singleton. This reproduces full traversal tie
    // order using local state.
    void finishSmallGraph(TransitionEngine& engine) {
        const auto count = engine.window.seeds.size();
        if (sparse_single) {
            for (std::size_t i = 0; i < count; ++i)
                states.push_back({initial[i], absent, initial_edges[i]});
        }
        const auto emit = [&](const PathState& path, std::initializer_list<std::uint32_t> chain) {
            const auto anchor = engine.window.last_anchor;
            if (anchor && *anchor > path.last_seed && path.counts.anchors == 0) return;
            FinishedPath finished;
            ++finals;
            if (finish(path, engine, finished)) {
                if (sparse_single) {
                    if (chain.size() == 1) finished.witness = *chain.begin();
                    else {
                        finished.witness = states.size();
                        states.push_back({path, *chain.begin(), absent});
                    }
                } else finished.seeds.assign(chain);
                results.retain(std::move(finished), settings.common.outFilterMultimapScoreRange, mate_scores);
            } else ++rejected_finals;
        };
        if (count == 2) {
            if (sparse_single) {
                if (!success_edges.empty()) {
                    ++expanded;
                    ++normal_edge_reuses;
                    emit(graph.follow(initial[0], success_edges.front().step, histories), {0, 1});
                }
            } else {
                const auto pair = pairs.find(1);
                if (pair != pairs.end()) {
                    ++expanded;
                    emit(graph.follow(initial[0], pair->second, histories), {0, 1});
                }
            }
        }
        emit(initial[0], {0});
        if (count == 2 && engine.window.last_anchor != 0) emit(initial[1], {1});
    }

    // Different seed chains can reach the same path state. Keep the witness
    // required for tie breaking, then expand that state only once. A longer
    // tail outside a cached domain must be scored again before it can join.
    void searchGraph(TransitionEngine& engine, const SeedLinks* links) {
        using Clock = std::chrono::steady_clock;
        const auto& seeds = engine.window.seeds;
        const auto count = seeds.size();
        const auto record = [&](const PathState& path, std::uint64_t parent, std::uint64_t exon) {
            const auto hash = hashPath(path);
            const auto duplicate = [&](std::uint64_t id) {
                auto& old = states[id];
                if (!(old.path == path)) return false;
                bool replace;
                if (sparse_single) replace = chainBefore(id, parent, path.last_seed);
                else {
                    auto incoming = chain(parent);
                    incoming.push_back(path.last_seed);
                    replace = legacyBefore(chain(id), incoming);
                }
                if (replace) { old.parent = parent; old.exon = exon; }
                ++merged;
                return true;
            };
            const auto slot = hash & (label_slots.size() - 1);
            if (sparse_single) {
                if (label_slots[slot].generation == label_generation)
                    for (auto id = label_slots[slot].head; id != absent; id = states[id].next_hash)
                        if (states[id].hash == hash && duplicate(id)) return;
            } else {
                const auto [begin, end] = intern.equal_range(hash);
                for (auto it = begin; it != end; ++it) if (duplicate(it->second)) return;
            }
            const auto id = states.size();
            states.push_back({path, parent, exon});
            if (sparse_single) {
                auto& bucket = label_slots[slot];
                states.back().hash = hash;
                states.back().next_hash = bucket.generation == label_generation ? bucket.head : absent;
                bucket = {label_generation, id};
                auto& tail = end_tails[path.last_seed];
                if (tail == absent) end_heads[path.last_seed] = id;
                else states[tail].next_end = id;
                tail = id;
            } else {
                intern.emplace(hash, id);
                at_end[path.last_seed].push_back(id);
            }
        };
        for (std::uint32_t i = 0; i < count; ++i) {
            if (links && !((links->starts >> i) & 1)) continue;
            record(initial[i], absent, initial_edges[i]);
            if (engine.window.last_anchor == i) break;
        }
        for (std::uint32_t i = 0; i < count; ++i) {
            std::size_t bucket_position = 0;
            for (auto id = sparse_single ? end_heads[i] : (at_end[i].empty() ? absent : at_end[i][0]);
                 id != absent;
                 id = sparse_single ? states[id].next_end :
                    (++bucket_position < at_end[i].size() ? at_end[i][bucket_position] : absent)) {
                // Keep indices across record(), which can reallocate states.
                const auto node = states[id];
                const auto& path = node.path;
                const auto anchor = engine.window.last_anchor;
                if ((!links || ((links->finishes >> i) & 1)) &&
                    !(anchor && *anchor > i && path.counts.anchors == 0)) {
                    const auto before = diagnostics ? Clock::now() : Clock::time_point{};
                    FinishedPath finished;
                    ++finals;
                    if (finish(path, engine, finished)) {
                        if (sparse_single) finished.witness = id;
                        else finished.seeds = chain(id);
                        results.retain(std::move(finished), settings.common.outFilterMultimapScoreRange, mate_scores);
                    } else ++rejected_finals;
                    if (diagnostics) finish_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - before).count();
                }
                const bool original_tail = path == initial[i];
                const auto expand = [&](std::uint32_t j, const Geometry& relation, const GraphStep* prepared,
                                        const TailDomain* domain = nullptr, std::uint64_t* exceptional_head = nullptr,
                                        std::uint64_t mismatch_delta = 0) {
                    if (anchor && j > *anchor && path.counts.anchors == 0) return;
                    if (relation.covered || path.blocks == block_capacity) return;
                    PathState next;
                    GraphStep step;
                    if (sparse_single) {
                        if (domain->contains(path.last.length)) {
                            if (!prepared) return; // The cached domain shares this local failure.
                            if (path.counts.mismatches + mismatch_delta > engine.read.budget.mismatch_limit) {
                                ++normal_budget_rejections;
                                return;
                            }
                            ++normal_edge_reuses;
                            step = original_tail ? *prepared :
                                graph.rebase(path, initial[i].last.length, *prepared, node.exon);
                        } else {
                            ++exception_requests;
                            const auto before = diagnostics ? Clock::now() : Clock::time_point{};
                            const auto chosen = exceptionalStep(engine, path, node.exon, j, relation, *exceptional_head);
                            if (diagnostics) exception_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - before).count();
                            if (!chosen) return;
                            step = *chosen;
                        }
                    } else if (original_tail) {
                        if (!prepared) return;
                        step = *prepared;
                    } else {
                        if (!engine.join(path, j, relation, next)) return;
                        step = graph.record(path, next, node.exon, seeds[j], histories, initial_edges[j]);
                    }
                    ++expanded;
                    record(graph.follow(path, step, histories), id, step.exon);
                };
                if (sparse_single) {
                    for (auto k = success_begin[i]; k < success_begin[i + 1]; ++k) {
                        auto& edge = success_edges[k];
                        expand(edge.target, edge.relation, &edge.step, &edge.domain,
                               &edge.exceptional_head, edge.mismatch_delta);
                    }
                    if (!original_tail) for (auto k = deferred_begin[i]; k < deferred_begin[i + 1]; ++k) {
                        auto& request = deferred_pairs[k];
                        expand(request.target, request.relation, nullptr, &request.domain, &request.exceptional_head);
                    }
                } else {
                    for (std::uint32_t j = i + 1; j < count; ++j) {
                        const auto index = std::size_t(i) * count + j;
                        const auto found = original_tail ? pairs.find(index) : pairs.end();
                        expand(j, relations[index], found == pairs.end() ? nullptr : &found->second);
                    }
                }
            }
        }
    }

public:
    void solveExhaustive(TransitionEngine& engine) {
        histories.reset(); extensions.reset(); transitions.reset();
        results.reset(engine);
        std::vector<FinishedPath> all;
        std::vector<std::uint32_t> selected;
        const auto visit = [&](auto&& self, const PathState& path) -> void {
            const auto anchor = engine.window.last_anchor;
            if (!(anchor && *anchor > path.last_seed && path.counts.anchors == 0)) {
                FinishedPath c;
                if (finish</*exhaustive=*/true>(path, engine, c)) { c.seeds = selected; all.push_back(std::move(c)); }
            }
            for (std::uint32_t j = path.last_seed + 1; j < engine.window.seeds.size(); ++j) {
                if (anchor && j > *anchor && path.counts.anchors == 0) continue;
                PathState next;
                if (!engine.join(path, j, geometry(engine.window.seeds[path.last_seed], engine.window.seeds[j]), next)) continue;
                selected.push_back(j);
                self(self, next);
                selected.pop_back();
            }
        };
        for (std::uint32_t i = 0; i < engine.window.seeds.size(); ++i) {
            selected = {i};
            visit(visit, initialPath(engine.window, i));
            if (engine.window.last_anchor == i) break;
        }
        results.reference(std::move(all), settings.common.outFilterMultimapScoreRange, mate_scores);
    }
    Settings settings;
    bool bound_applicable;
    Score positive_sj_bonus;
    std::uint64_t bound_window_limit;
    HistoryPool histories;
    ExtensionCache extensions;
    TransitionCache transitions;
    WindowResults results;
    std::array<Score, 2> mate_scores{};
    AlignmentCandidate streamed_candidate{};
private:
    struct Node {
        PathState path;
        std::uint64_t parent, exon, next_hash = absent, next_end = absent, hash = 0;
    };
    struct LabelSlot { std::uint64_t generation = 0, head = absent; };
    struct SuccessEdge {
        std::uint32_t target; Geometry relation; GraphStep step; TailDomain domain;
        std::uint64_t mismatch_delta = 0, exceptional_head = absent;
    };
    struct DeferredPair {
        std::uint32_t target; Geometry relation; TailDomain domain;
        std::uint64_t exceptional_head = absent;
    };
    struct ExceptionalEdge {
        GraphStep step; TailDomain domain;
        std::uint64_t prototype_length, mismatch_delta, next;
    };
    std::optional<GraphStep> exceptionalStep(TransitionEngine& engine, const PathState& path,
        std::uint64_t exon, std::uint32_t target, const Geometry& relation, std::uint64_t& head) {
        for (auto i = head; i != absent; i = exceptional_edges[i].next) {
            const auto& cached = exceptional_edges[i];
            if (!cached.domain.contains(path.last.length)) continue;
            ++exception_cache_hits;
            if (path.counts.mismatches + cached.mismatch_delta > engine.read.budget.mismatch_limit) return {};
            return graph.rebase(path, cached.prototype_length, cached.step, exon);
        }
        ++exception_checks;
        PathState next;
        TailDomain domain;
        if (!engine.join(path, target, relation, next, &domain)) return {};
        const auto step = graph.record(path, next, exon, engine.window.seeds[target], histories, initial_edges[target]);
        const auto id = exceptional_edges.size();
        exceptional_edges.push_back({step, domain, path.last.length,
            next.counts.mismatches - path.counts.mismatches, head});
        head = id;
        return step;
    }
    bool sparse_single = false;
    WorkVector<SuccessEdge> success_edges;
    WorkVector<DeferredPair> deferred_pairs;
    WorkVector<ExceptionalEdge> exceptional_edges;
    WorkVector<std::size_t> success_begin, deferred_begin;
    WorkVector<std::uint64_t> previous_same_end;
    std::vector<std::uint32_t> chain(std::uint64_t id) const {
        std::vector<std::uint32_t> result;
        for (; id != absent; id = states[id].parent) result.push_back(states[id].path.last_seed);
        std::reverse(result.begin(), result.end());
        return result;
    }
    WorkVector<std::uint64_t> end_heads, end_tails;
    std::vector<LabelSlot> label_slots;
    std::uint64_t label_generation = 0;
    WorkVector<std::uint32_t> chain_left, chain_right;
    void fillChain(std::uint64_t id, WorkVector<std::uint32_t>& buffer) {
        buffer.clear();
        for (; id != absent; id = states[id].parent) buffer.push_back(states[id].path.last_seed);
    }
    bool chainBefore(std::uint64_t a, std::uint64_t b, std::uint32_t append = UINT32_MAX) {
        fillChain(a, chain_left);
        chain_right.clear();
        if (append != UINT32_MAX) chain_right.push_back(append);
        for (; b != absent; b = states[b].parent) chain_right.push_back(states[b].path.last_seed);
        auto left = chain_left.rbegin(), right = chain_right.rbegin();
        for (; left != chain_left.rend() && right != chain_right.rend(); ++left, ++right)
            if (*left != *right) return *left < *right;
        return chain_left.size() > chain_right.size();
    }
public:
    void preallocate(const WorkspaceBudget& budget) {
        // Reserve the exact search budget up front. Report exhaustion explicitly to preserve every
        // required label within the fixed allocation.
        const auto available = !budget.scratch_bytes_max || budget.scratch_bytes_max == UINT64_MAX ?
            std::uint64_t(256) * 1024 * 1024 : budget.scratch_bytes_max;
        const auto bytes = [](std::size_t n) {
            const auto seeds = std::min<std::size_t>(n, 16384);
            return sizeof(GraphWorkspace) + HistoryPool::bytes(n) + StitchGraph::bytes(2 * n, seeds) +
                n * (sizeof(Node) + 2 * sizeof(LabelSlot) + sizeof(ExceptionalEdge)) +
                (n / 2) * (sizeof(SuccessEdge) + sizeof(DeferredPair)) +
                (n / 16) * sizeof(FinishedPath) +
                seeds * (sizeof(PathState) + 6 * sizeof(std::uint64_t) + 2 * sizeof(std::uint32_t)) + 16;
        };
        std::size_t n = 1024;
        if (bytes(n) > available) throw WorkspaceCapacity{};
        while (n < 1048576 && bytes(n * 2) <= available) n *= 2;
        const auto seeds = std::min<std::size_t>(n, 16384);
        states.freeze(n); histories.preallocate(n); graph.preallocate(2 * n, seeds);
        label_slots.resize(2 * n);
        success_edges.freeze(n / 2); deferred_pairs.freeze(n / 2); exceptional_edges.freeze(n);
        initial.freeze(seeds); initial_edges.freeze(seeds); previous_same_end.freeze(seeds);
        success_begin.freeze(seeds + 1); deferred_begin.freeze(seeds + 1);
        end_heads.freeze(seeds); end_tails.freeze(seeds);
        chain_left.freeze(seeds); chain_right.freeze(seeds);
        results.preallocate(n / 16, this, [](void* context, std::uint64_t a, std::uint64_t b) {
            return static_cast<GraphWorkspace*>(context)->chainBefore(a, b);
        });
    }
private:
    WorkspaceIdentity identity_;
    StitchGraph graph;
    WorkVector<Node> states;
    std::unordered_multimap<std::uint64_t, std::uint64_t> intern;
    std::unordered_map<std::size_t, GraphStep> pairs;
    std::vector<std::vector<std::uint64_t>> at_end;
    WorkVector<PathState> initial;
    WorkVector<std::uint64_t> initial_edges;
    std::vector<Geometry> relations;
    bool diagnostics = false;
    std::uint64_t se_bound_evaluated = 0, se_bound_skipped = 0, se_bound_capacity_blocked = 0;
    std::uint64_t windows_seen = 0, pairs_seen = 0, edges_seen = 0, expanded = 0, merged = 0;
    std::uint64_t finals = 0, rejected_finals = 0, peak_labels = 0, peak_edges = 0;
    std::uint64_t build_ns = 0, search_ns = 0, finish_ns = 0;
    std::uint64_t same_end_reuses = 0, normal_edge_reuses = 0, exception_requests = 0, exception_checks = 0;
    std::uint64_t exception_cache_hits = 0, exception_ns = 0, normal_budget_rejections = 0;
};

template<std::size_t capacity>
void deliverTo(const FinalPath<capacity>& path, CandidateId id, const AlignmentWindow& window,
    const MappingRead& read, const ReferenceMetadata& metadata, AlignmentCandidate& result) {
    result.id = id;
    result.window = window.id;
    result.chromosome = window.chromosome;
    result.orientation = window.orientation;
    const auto original = static_cast<unsigned>(window.orientation) ^ read.revert_strand;
    result.original_read_orientation = static_cast<Orientation>(original);
    if (path.mate >= 0) result.single_mate = static_cast<MateId>(path.mate);
    else result.single_mate.reset();
    const auto& first = path.segments[0];
    result.read_start = ReadOffset{first.read};
    result.original_read_start = ReadOffset{original ? read.budget.legacy_Lread - first.read - path.mapped : first.read};
    result.read_length = path.mapped;
    result.genome_start = GenomeOffset{first.genome};
    result.genome_length = path.genome_length;
    result.chromosome_start = metadata.chromosomes[window.chromosome.value].start.value;
    const auto blocks = capacity == 1 ? 1u : path.blocks;
    result.blocks.clear();
    result.boundaries.clear();
    result.blocks.reserve(blocks);
    result.boundaries.reserve(blocks - 1);
    for (unsigned i = 0; i < blocks; ++i) {
        const auto& segment = path.segments[i];
        result.blocks.push_back({ReadOffset{segment.read}, GenomeOffset{segment.genome}, segment.length,
            static_cast<MateId>(segment.mate), segment.junction == absent ? std::optional<JunctionId>{} : JunctionId{segment.junction}});
        if (i + 1 == blocks) continue;
        const auto& boundary = segment.following;
        result.boundaries.push_back({boundary.code == -3 ? BoundaryKind::MateGap :
            boundary.code == -2 ? BoundaryKind::Insertion : boundary.code == -1 ? BoundaryKind::Deletion : BoundaryKind::Intron,
            boundary.code >= 0 && boundary.code <= 6 ? static_cast<Motif>(boundary.code) : Motif::Noncanonical,
            static_cast<std::uint8_t>(boundary.annotation), static_cast<Strand>(boundary.strand), boundary.left, boundary.right});
    }
    const auto& c = path.counts;
    result.metrics = {path.score, c.matches, c.mismatches, path.mapped, 0, c.gaps, c.gap_bases,
        c.deletions, c.deletion_bases, c.insertions, c.insertion_bases, c.unique, c.anchors,
        path.motif_counts, static_cast<Strand>(path.motif_strand), path.spliced};
}

template<std::size_t capacity>
AlignmentCandidate deliver(const FinalPath<capacity>& path, CandidateId id,
    const AlignmentWindow& window, const MappingRead& read, const ReferenceMetadata& metadata) {
    AlignmentCandidate result{};
    deliverTo(path, id, window, read, metadata, result);
    return result;
}

// Two complete mates have a fixed reference span [begin,end), including any
// gap between the mates. Only the two read lengths contribute matches.
bool emitCompletePair(const TransitionEngine& engine, Score positive_sj_bonus, const auto& emit) {
    const auto& window = engine.window;
    const auto& a = window.seeds[0];
    const auto& b = window.seeds[1];
    const auto& settings = engine.settings;
    const auto& force = settings.force;
    const auto& read = engine.read;
    if (a.mate == b.mate || a.sjdb || b.sjdb || read.mates.size() != 2 ||
        a.read_start.value != 0 || b.read_start.value != a.length + 1 ||
        a.length != read.mates[static_cast<unsigned>(a.mate)].clipped_length ||
        b.length != read.mates[static_cast<unsigned>(b.mate)].clipped_length ||
        b.read_start.value + b.length != read.budget.legacy_Lread ||
        !a.length || !b.length || engine.sequence[a.length] != BaseCode::MateSpacer ||
        (window.last_anchor && *window.last_anchor > 1) ||
        !settings.common.alignTranscriptsPerWindowNmax || !settings.common.alignSoftClipAtReferenceEnds ||
        force[0][0] || force[0][1] || force[1][0] || force[1][1]) return false;

    const auto begin = a.genome_start.value, right = b.genome_start.value;
    const auto left_end = begin + a.length, end = right + b.length;
    if (begin > right || left_end > end ||
        settings.mate_gap > absent - end || settings.protrusion > absent - end) return false;
#ifdef KRINON_KEEP_OVERLAPPING_EXONS_ONLY
    if (right > left_end) return false;
#else
    // Match crossMate: zero is unlimited, and the upper bound is inclusive.
    if (settings.mate_gap && right > left_end + settings.mate_gap) return false;
#endif
    const auto span = end - begin;
    const auto matched = a.length + b.length;
    const auto score = scoreWithSpan(static_cast<Score>(matched), span,
                                     settings.score.scoreGenomicLengthLog2scale);
    // solveDirect visits the pair first. Its score must strictly exceed both singleton bounds to
    // leave both running mate scores intact.
    const auto limit = std::int64_t(std::max(a.length, b.length)) +
        settings.common.outFilterMultimapScoreRange + positive_sj_bonus;
    if (score <= limit) return false;

    // Both inner extensions stop at the spacer. Restore the per-read
    // coordinates and mate boundary only for the ordinary output projection.
    const auto initial = initialPath(window, 0);
    FinalPath<2> path;
    path.score = score;
    path.genome_length = span;
    path.mapped = matched;
    path.counts = initial.counts;
    path.counts.matches += b.length;
    path.counts.unique += b.repeat_count == 1;
    path.counts.anchors += b.anchor || window.last_anchor == 1;
    path.blocks = 2;
    path.segments[0] = initial.last;
    path.segments[0].following.code = -3;
    path.segments[1] = {b.read_start.value, right, b.length, absent, static_cast<unsigned>(b.mate), {}};
    emit(path);
    return true;
}

struct MergedStream {
    ISingleWindowSink& sink;
    std::size_t retained = 0;
    Score best = std::numeric_limits<Score>::min();
};

// Pruning must preserve STAR's per-read capacity stop. Bound total occupancy by the uniform
// per-window limit, then by possible paths in live windows. If both bounds reach the cap, retry
// the uniform bound on the remaining windows as candidates accumulate.
struct WindowCapacity {
    bool safe = false;
    std::uint64_t remaining = 0;

    void countPaths(const WindowBatch& batch, const StitchCommonConfig& config) {
        // Each nonempty subset yields at most one path. Leave one window
        // free for the stop check, then charge only its live predecessors.
        const auto width = config.alignTranscriptsPerWindowNmax;
        const auto limit = config.alignTranscriptsPerReadNmax;
        std::uint64_t space = limit > width ? limit - width : 0;
        std::uint64_t previous = 0;
        for (const auto& window : batch.windows) {
            if (!window.alive || window.seeds.empty()) continue;
            ++remaining;
            space -= std::min(previous, space);
            const auto n = window.seeds.size();
            previous = n < 64 ? std::min<std::uint64_t>(width, (1ULL << n) - 1) : width;
        }
        safe = space > 0;
    }

    void checkSuffix(std::uint64_t retained, const StitchCommonConfig& config) {
        // The stop check guarantees retained < limit. Divide the available capacity to test
        // retained + remaining * width < limit safely.
        const auto width = config.alignTranscriptsPerWindowNmax;
        const auto limit = config.alignTranscriptsPerReadNmax;
        if (width && remaining <= (limit - retained - 1) / width) safe = true;
        --remaining;
    }
};

// Traverse live windows in delivery order. Only prune after proving capacity
// and score safety, then emit retained paths in the original tie order.
// Merged reads may stream paths directly to the paired overlap refiner.
template<bool merged = false>
Status run(const MappingRead& read, const WindowBatch& windows, const ReferenceView& view,
    const GenomeReferenceData& reference, GraphWorkspace& scratch, CandidateSet& out,
    bool exhaustive = false, MergedStream* stream = nullptr) {
    out = CandidateSet{};
    out.generation = view.generation;
    out.markers = windows.markers;
    scratch.mate_scores = {};
    const auto& config = scratch.settings.common;
    // A sufficiently high ordinary score settles the chimera gate for unmerged pairs. Exhaustive
    // comparisons visit every eligible window.
    const bool conditional = config.chimeric && config.chimeric_min_drop > 0 && read.mates.size() == 2;
    const bool may_prune = !merged && !exhaustive && (!config.chimeric || conditional) && scratch.bound_applicable;
    const auto past_cutoff = [&](std::int64_t score) {
        return score + config.chimeric_min_drop > std::int64_t(read.budget.biological_bases);
    };
    const bool single_bound = may_prune && read.mates.size() == 1;
    const bool selected_only = may_prune && (scratch.settings.selected_alignments_only || conditional) &&
        !scratch.tracing() && config.outFilterMultimapScoreRange >= 0;
    const bool prove_capacity = single_bound || selected_only;
    WindowCapacity capacity{may_prune && windows.windows.size() <= scratch.bound_window_limit};
    if (prove_capacity && !capacity.safe) capacity.countPaths(windows, config);

    for (const auto& window : windows.windows) {
        if (!window.alive || window.seeds.empty()) continue;
        const auto retained = merged && stream ? stream->retained : out.candidates.size();
        if (config.alignTranscriptsPerWindowNmax >= config.alignTranscriptsPerReadNmax ||
            retained >= config.alignTranscriptsPerReadNmax - config.alignTranscriptsPerWindowNmax) {
            out.markers.diagnostics.push_back({Diagnostic::Level::Warning, Stage::Stitch, {}, {},
                "alignTranscriptsPerReadNmax", "remaining stitch windows were skipped"});
            break;
        }
        if (prove_capacity && !capacity.safe) {
            capacity.checkSuffix(retained, config);
            if (single_bound && !capacity.safe && out.best) scratch.recordSingleWindowCapacityBlock();
        }
        const bool prune_windows = capacity.safe;
        SeedLinks permitted;
        const SeedLinks* links = nullptr;
        std::int64_t best = out.best ? out.candidates[out.best->value].metrics.score : 0;
#ifndef KRINON_KEEP_ALL_WINDOW_SEEDS
        const auto n = window.seeds.size();
        const bool dense = prune_windows && single_bound && n >= 8 && n <= 64 &&
            !scratch.settings.join_collinear_seeds && !window.last_anchor && !scratch.tracing() &&
            read.budget.legacy_Lread <= 255 && config.outFilterMultimapScoreRange >= 0 &&
            config.alignTranscriptsPerWindowNmax && scratch.settings.score.scoreInsOpen == -2 &&
            scratch.settings.score.scoreInsBase == -2;
        if (dense && best + 8 < std::int64_t(read.budget.legacy_Lread)) {
            // A valid singleton in this window is a lower bound even
            // before any other window has supplied a candidate.
            const auto& seeds = window.seeds;
            const auto it = std::max_element(seeds.begin(), seeds.end(),
                [](const auto& a, const auto& b) { return a.length < b.length; });
            TransitionEngine trial(reference, read, window, scratch.settings, scratch.histories,
                                   scratch.extensions, scratch.transitions);
            FinalPath<1> path;
            if (finish(initialPath(window, it - seeds.begin()), trial, path))
                best = std::max<std::int64_t>(best, path.score);
        }
#endif
        const bool ordinary = !config.chimeric || (selected_only && past_cutoff(best));
        if (prune_windows && ordinary && (out.best || best > 0)) {
            const auto threshold = best - std::max(0, config.outFilterMultimapScoreRange);
            auto reward = scratch.positive_sj_bonus;
            auto required = threshold;
            if (single_bound) {
                const auto& pieces = window.seeds;
                const auto& filter = scratch.settings.junction_filter;
                // Every annotated transfer starts on the preceding seed's
                // diagonal or directly links pieces of a synthetic junction.
                if (reward && filter && pieces.size() > 1 &&
                    std::none_of(pieces.begin(), pieces.end() - 1, [&](const WindowSeed& seed) {
                        return seed.sjdb.encoded() != absent || filter->possibleStart(
                            seed.read_start.value, seed.genome_start.value, read.budget.legacy_Lread);
                    })) reward = 0;
                const auto bonus = std::int64_t(reward) *
                    std::int64_t(std::min<std::size_t>(pieces.size(), block_capacity) - 1);
                // Base points are bounded by genomic span. At scale -0.25 a span of at least 64
                // costs at least two points. Junction rewards are accounted for separately.
                if (scratch.settings.score.scoreGenomicLengthLog2scale == -0.25 &&
                    threshold >= bonus + 64) required += 2;
            }
            const std::array<Score, 2>* mate_limits = nullptr;
#ifndef KRINON_KEEP_PAIRED_WINDOW_BOUND
            if (selected_only) {
                // A skipped mate score below the final selection threshold
                // can only affect other unselected scores. Capacity is safe
                // even if every remaining window fills all of its slots.
                const auto& seeds = window.seeds;
                const auto mate = seeds.front().mate;
                if (seeds.back().mate == mate) {
                    const auto bonus = std::int64_t(reward) *
                        std::int64_t(std::min<std::size_t>(seeds.size(), block_capacity) - 1);
                    const auto upper = std::int64_t(read.mates[static_cast<unsigned>(mate)].clipped_length) + bonus;
                    if (upper < required && std::all_of(seeds.begin(), seeds.end(),
                            [mate](const auto& seed) { return seed.mate == mate; })) continue;
                }
            } else if (!single_bound) mate_limits = &scratch.mate_scores;
#endif
            const auto bound = single_bound
                ? windowScoreBound(reference, read, window, reward, required, mate_limits)
                : pairedWindowScoreBound(reference, read, window, reward, required, mate_limits,
                                         scratch.settings.junction_filter.get());
            const bool skip = bound.maximum < required && (single_bound || selected_only ||
                (bound.mates[0] <= scratch.mate_scores[0] && bound.mates[1] <= scratch.mate_scores[1]));
            if (single_bound) scratch.recordSingleWindowBound(skip);
            if (skip) continue;
#ifndef KRINON_KEEP_ALL_WINDOW_SEEDS
            if (dense && threshold > 0) {
                if (!viableSeeds(reference, read, window, reward, required, permitted)) continue;
                links = &permitted;
            }
#endif
        }
        TransitionEngine engine(reference, read, window, scratch.settings, scratch.histories, scratch.extensions, scratch.transitions);
        WindowCandidates candidates{window.id, {}};
        const auto emit = [&](const auto& path, std::size_t index = 0, std::size_t count = 1) {
            if constexpr (merged) {
                if (stream) {
                    // Count every retained SE path, even if projection later
                    // rejects it. Only the head contributes to the SE best.
                    if (!index) stream->best = std::max(stream->best, path.score);
                    deliverTo(path, CandidateId{stream->retained++}, window, read,
                              *view.metadata, scratch.streamed_candidate);
                    stream->sink.accept(scratch.streamed_candidate, index, count);
                    return;
                }
            }
            const CandidateId id{out.candidates.size()};
            out.candidates.push_back(deliver(path, id, window, read, *view.metadata));
            candidates.ordered.push_back(id);
        };
        if (!exhaustive && scratch.canExtendSingleSeed(window)) {
            FinalPath<1> path;
            if (!finish(initialPath(window, 0), engine, path)) continue;
            // A nonnegative score range admits the sole result against its own
            // window best, independently of the best score of previous windows.
            scratch.mate_scores[path.mate] = std::max(scratch.mate_scores[path.mate], path.score);
            if constexpr (merged)
                if (std::int64_t(path.score) + config.outFilterMultimapScoreRange < 0) continue;
            if (!merged || !stream) candidates.ordered.reserve(1);
            emit(path);
#if !defined(KRINON_KEEP_SEPARATE_MATE_EXONS) && !defined(KRINON_KEEP_UNSELECTED_PATHS)
        } else if (GraphWorkspace::direct_paired && selected_only && prune_windows && ordinary &&
                   window.seeds.size() == 2 && emitCompletePair(engine, scratch.positive_sj_bonus, emit)) {
            // The complete mates supplied the only eligible result.
#endif
        } else {
            if (merged || config.chimeric) scratch.solveInOrder(engine);
            else if (exhaustive) scratch.solveExhaustive(engine);
#ifndef KRINON_KEEP_UNSELECTED_PATHS
            else if (selected_only && prune_windows) scratch.solve(engine, links, static_cast<Score>(best));
#endif
            else scratch.solve(engine, links);
            if (scratch.results.size() == 0) continue;
            auto count = scratch.results.size();
            if (conditional && selected_only && prune_windows) {
                // Apply the cutoff only after all replacements in the current
                // window. The capacity proof includes every discarded entry.
                const auto top = std::max<std::int64_t>(best, scratch.results[0].score);
                if (past_cutoff(top)) {
                    const auto minimum = top - config.outFilterMultimapScoreRange;
                    while (count && scratch.results[count - 1].score < minimum) --count;
                    if (!count) continue;
                }
            }
            if (!merged || !stream) candidates.ordered.reserve(count);
            for (std::size_t i = 0; i < count; ++i) emit(scratch.results[i], i, count);
        }
        if (merged && stream) continue;
        const auto first = candidates.ordered.front();
        const auto& candidate = out.candidates[first.value];
        if (!out.best || candidate.metrics.score > out.candidates[out.best->value].metrics.score ||
            (candidate.metrics.score == out.candidates[out.best->value].metrics.score &&
             candidate.genome_length < out.candidates[out.best->value].genome_length)) out.best = first;
        out.windows.push_back(std::move(candidates));
    }
    if (merged && stream) return std::monostate{};
    if (!out.best || out.candidates[out.best->value].metrics.score == 0) {
        out.best.reset(); out.windows.clear(); out.candidates.clear();
        out.markers.legacy_map_marker = legacy_marker::no_stitched_alignment;
    }
    return std::monostate{};
}

template<bool merged>
class SingleStitcher final : public ISingleStitcher {
public:
    explicit SingleStitcher(std::shared_ptr<const GenomeReferenceData> reference)
        : reference_(std::move(reference)),
          junction_filter_(std::make_shared<JunctionFilter>(reference_->junctions())) {}
    std::string_view backendId() const noexcept override {
        return merged ? "krinon-merged-stitch-v1" : "krinon-single-stitch-v1";
    }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const SingleStitchConfig& config, const ScoreConfig& score,
        const ReferenceView& reference, const CompatibilityLimits& limits, const WorkspaceBudget& budget) const override {
        if constexpr (merged) {
            if (reference.semantic_id != reference_->semanticId() || limits.max_blocks < block_capacity ||
                config.common.alignTranscriptsPerWindowNmax == 0)
                return Failure{ErrorKind::Config, Stage::Stitch, {}, 1, "single stitch reference or capacity mismatch"};
        }
        Settings settings{config.common, score};
        settings.force[0] = config.force_end_extension;
        settings.join_collinear_seeds = !merged && config.join_collinear_seeds;
        settings.junction_filter = junction_filter_;
        try {
            auto workspace = std::make_unique<GraphWorkspace>(std::string(reference.semantic_id),
                std::move(settings), std::string(backendId()), true);
            // The merged walk keeps its active history and live candidates. The graph solver owns
            // a separate label pool.
            if constexpr (!merged) workspace->preallocate(budget);
            return std::unique_ptr<StageWorkspace>(std::move(workspace));
        } catch (const WorkspaceCapacity&) {
            return Failure{ErrorKind::Capacity, Stage::Stitch, {}, 1, "SE stitching workspace budget is too small"};
        } catch (const std::bad_alloc&) {
            return Failure{ErrorKind::Capacity, Stage::Stitch, {}, 1, "cannot preallocate SE stitching workspace"};
        }
    }
    Status stitchSingle(const SingleMappingRead& read, const WindowBatch& windows, const ReferenceView& view,
        const SingleStitchConfig&, const ScoreConfig&, StageWorkspace& workspace, CandidateSet& out) const override {
        try {
            return run<merged>(read.view(), windows, view, *reference_, static_cast<GraphWorkspace&>(workspace), out);
        } catch (const WorkspaceCapacity&) {
            out = CandidateSet{};
            return Failure{ErrorKind::Capacity, Stage::Stitch, {}, 1,
                "SE stitching preallocated workspace exhausted; increase scratch_bytes_max"};
        }
    }
    Status stitchSingleTo(const SingleMappingRead& read, const WindowBatch& windows,
        const ReferenceView& view, const SingleStitchConfig& config, const ScoreConfig& score,
        StageWorkspace& workspace, ISingleWindowSink& sink, bool& mapped) const override {
        if constexpr (!merged) {
            return ISingleStitcher::stitchSingleTo(read, windows, view, config, score, workspace, sink, mapped);
        } else {
            mapped = false;
            MergedStream stream{sink};
            CandidateSet markers{};
            auto status = run<true>(read.view(), windows, view, *reference_,
                static_cast<GraphWorkspace&>(workspace), markers, false, &stream);
            if (!std::holds_alternative<Failure>(status)) mapped = stream.retained && stream.best != 0;
            return status;
        }
    }
private:
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const JunctionFilter> junction_filter_;
};

class PairedStitcher final : public IPairedStitcher {
public:
    explicit PairedStitcher(std::shared_ptr<const GenomeReferenceData> reference)
        : reference_(std::move(reference)) {
#ifndef KRINON_KEEP_PAIRED_TRANSITIONS
        junction_filter_ = std::make_shared<JunctionFilter>(reference_->junctions());
#endif
    }
    std::string_view backendId() const noexcept override { return "krinon-paired-stitch-v1"; }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const PairedStitchConfig& config, const ScoreConfig& score,
        const ReferenceView& reference, const CompatibilityLimits&, const WorkspaceBudget&) const override {
        Settings settings{config.common, score, config.force_end_extension, config.alignMatesGapMax, config.protrusion_bases_max};
        settings.join_collinear_seeds = config.join_collinear_seeds;
        settings.junction_filter = junction_filter_;
#ifndef KRINON_KEEP_PAIRED_WINDOW_BOUND
        settings.selected_alignments_only = config.selected_alignments_only;
#endif
        auto workspace = std::make_unique<GraphWorkspace>(std::string(reference.semantic_id),
            std::move(settings), std::string(backendId()));
        if (config.common.chimeric) workspace->results.indexChimericPaths();
        return std::unique_ptr<StageWorkspace>(std::move(workspace));
    }
    Status stitchPair(const PairedMappingRead& read, const WindowBatch& windows, const ReferenceView& view,
        const PairedStitchConfig&, const ScoreConfig&, StageWorkspace& workspace, CandidateSet& out) const override {
        return run(read.view(), windows, view, *reference_, static_cast<GraphWorkspace&>(workspace), out);
    }
private:
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const JunctionFilter> junction_filter_;
};

} // namespace

Status exhaustiveReference(const MappingRead& read, const WindowBatch& windows, const ReferenceView& view,
    const GenomeReferenceData& reference, const Settings& settings, CandidateSet& out) {
    GraphWorkspace scratch(std::string(view.semantic_id), settings, "exhaustive-test-reference");
    return run(read, windows, view, reference, scratch, out, true);
}
} // namespace krinon_stitch

template<bool merged>
static Result<std::shared_ptr<const ISingleStitcher>> makeSingleStitcher(ReferenceLease reference) {
    return std::shared_ptr<const ISingleStitcher>(std::make_shared<krinon_stitch::SingleStitcher<merged>>(
        std::static_pointer_cast<const GenomeReferenceData>(std::move(reference))));
}
Result<std::shared_ptr<const ISingleStitcher>> makeKrinonSingleStitcher(ReferenceLease reference) {
    return makeSingleStitcher<false>(std::move(reference));
}
Result<std::shared_ptr<const ISingleStitcher>> makeKrinonMergedStitcher(ReferenceLease reference) {
    return makeSingleStitcher<true>(std::move(reference));
}
Result<std::shared_ptr<const IPairedStitcher>> makeKrinonPairedStitcher(ReferenceLease reference) {
    return std::shared_ptr<const IPairedStitcher>(std::make_shared<krinon_stitch::PairedStitcher>(
        std::static_pointer_cast<const GenomeReferenceData>(std::move(reference))));
}

} // namespace krinon::star2711b
