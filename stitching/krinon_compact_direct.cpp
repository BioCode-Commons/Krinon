#include "krinon_compact_direct.hpp"
#include "krinon_state.hpp"
#include "krinon_splice_scan.hpp"
#include "krinon_match_run.hpp"

#include <algorithm>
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

struct FinishedPath {
    std::array<Segment, block_capacity> segments;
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

bool finish(const PathState& path, TransitionEngine& engine, FinishedPath& result) {
    const auto& config = engine.settings.common;
    const auto length = engine.read.budget.legacy_Lread;
    if (path.read_end == 0) return false;
    result.blocks = path.blocks;
    result.counts = path.counts;
    result.score = path.score;
    result.mapped = 0;
    result.genome_length = 0;
    result.motif_counts = {};
    result.motif_strand = 0;
    result.mate = -1;
    result.spliced = false;
    result.seeds.clear();
    result.witness = absent;
    engine.histories.unpack(path, result.segments);
    auto& first = result.segments[0];
    auto& last = result.segments[path.blocks - 1];
    auto read_end = path.read_end, genome_end = path.genome_end;
    const auto orientation = static_cast<unsigned>(engine.window.orientation);
    const auto original = orientation ^ engine.read.revert_strand;
    for (unsigned phase = 0; phase < 2; ++phase) {
        const bool left = (phase ^ original) == 0;
        if (left ? first.read == 0 : read_end >= length) continue;
        const auto mate = left ? first.mate : last.mate;
        const auto forced = engine.settings.force[mate][left ? orientation != mate : orientation == mate];
        const auto extension = engine.extend({left ? first.read - 1 : read_end + 1,
            left ? first.genome - 1 : genome_end + 1, left ? first.read : length - read_end - 1,
            read_end - first.read + 1, result.counts.mismatches, left ? -1 : 1, forced});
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
    for (unsigned i = 0; i < result.blocks; ++i) result.mapped += result.segments[i].length;
    for (unsigned i = 0; i + 1 < result.blocks; ++i) {
        const auto& current = result.segments[i];
        const auto& next = result.segments[i + 1];
        const auto& boundary = current.following;
        if (boundary.code < 0) continue;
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
        unsigned second = 1;
        while (result.segments[second - 1].following.code != -3) ++second;
        const auto& before = result.segments[second - 1];
        const auto& after = result.segments[second];
        if (before.genome + before.length > after.genome) {
            if (first.genome > after.genome + first.read + engine.settings.protrusion ||
                before.genome + before.length > last.genome + length - last.read + engine.settings.protrusion) return false;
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
    const auto scale = engine.settings.score.scoreGenomicLengthLog2scale;
    if (scale != 0) {
        result.score += int(std::ceil(std::log2(double(last.genome + last.length - first.genome)) * scale - 0.5));
        result.score = std::max(0, result.score);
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

// The legacy include-before-exclude traversal puts a longer common-prefix
// chain first. Retain this order without materializing the recursion tree.
bool legacyBefore(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b) {
    const auto count = std::min(a.size(), b.size());
    for (std::size_t i = 0; i < count; ++i)
        if (a[i] != b[i]) return a[i] < b[i];
    return a.size() > b.size();
}

class WindowResults {
public:
    using Order = bool (*)(void*, std::uint64_t, std::uint64_t);
    void preallocate(std::size_t count, void* context, Order order) {
        storage.freeze(count); order_context = context; witness_before = order;
    }
    bool before(const FinishedPath& a, const FinishedPath& b) const {
        return witness_before ? witness_before(order_context, a.witness, b.witness) : legacyBefore(a.seeds, b.seeds);
    }
    void reset(std::size_t capacity) {
        maximum = capacity;
        storage.clear();
        best = std::numeric_limits<Score>::min();
    }
    void retain(FinishedPath&& candidate, Score range, std::array<Score, 2>& mate_scores) {
        best = std::max(best, candidate.score);
        if (candidate.mate >= 0) mate_scores[candidate.mate] = std::max(mate_scores[candidate.mate], candidate.score);
        const auto eligible = [&](const FinishedPath& path) {
            return std::int64_t(path.score) + range >= best ||
                (path.mate >= 0 && std::int64_t(path.score) + range >= mate_scores[path.mate]);
        };
        std::erase_if(storage, [&](const auto& old) { return !eligible(old); });
        if (!eligible(candidate)) return;
        for (const auto& old : storage) {
            // Different mate classes have different eligibility thresholds.
            // A paired dominator can leave the final score range while its
            // single-mate subset remains eligible. Defer that comparison.
            if (old.mate != candidate.mate) continue;
            const auto shared = overlap(candidate, old);
            if (candidate.mapped != shared) continue;
            if (old.score > candidate.score ||
                (old.score == candidate.score && (old.mapped > candidate.mapped ||
                 !before(old, candidate)))) return;
        }
        std::erase_if(storage, [&](const auto& old) {
            return old.mate == candidate.mate && old.score <= candidate.score &&
                overlap(candidate, old) == old.mapped;
        });
        storage.push_back(std::move(candidate));
    }
    void complete() {
        if (!storage.empty() && std::any_of(storage.begin(), storage.end(),
                [&](const auto& c) { return c.mate != storage.front().mate; })) {
            // Scores and per-mate thresholds are now final. Mark before
            // compacting so vector moves cannot invalidate coverage witnesses.
            std::vector<bool> dominated(storage.size(), false);
            for (std::size_t i = 0; i < storage.size(); ++i) {
                const auto& candidate = storage[i];
                for (std::size_t j = 0; j < storage.size() && !dominated[i]; ++j) {
                    const auto& other = storage[j];
                    if (other.mate == candidate.mate || other.score < candidate.score ||
                        overlap(candidate, other) != candidate.mapped) continue;
                    dominated[i] = other.score > candidate.score || other.mapped > candidate.mapped ||
                        before(candidate, other);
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
    // Independent batch policy for the small-window oracle: no incremental
    // retention, capacity pruning, graph or state merging.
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
                dominated = all[j].score > all[i].score || all[j].mapped > all[i].mapped ||
                    legacyBefore(all[i].seeds, all[j].seeds);
            }
            if (!dominated) storage.push_back(all[i]);
        }
        complete();
    }
    const FinishedPath& operator[](std::size_t position) const { return storage[position]; }
    std::size_t size() const { return storage.size(); }
private:
    std::size_t maximum = 0;
    Score best = 0;
    WorkVector<FinishedPath> storage;
    void* order_context = nullptr;
    Order witness_before = nullptr;
};

class DirectWorkspace final : public StageWorkspace {
public:
    DirectWorkspace(std::string reference, Settings settings, std::string backend, bool sparse_single = false)
        : settings(std::move(settings)), sparse_single(sparse_single), identity_{std::move(backend), 2, std::move(reference)} {
        bound_applicable = scoreBoundApplicable(this->settings.score);
        positive_sj_bonus = std::max(0, this->settings.score.sjdbScore);
        const auto& common = this->settings.common;
        bound_window_limit = common.alignTranscriptsPerWindowNmax && common.alignTranscriptsPerReadNmax ?
            (common.alignTranscriptsPerReadNmax - 1) / common.alignTranscriptsPerWindowNmax : 0;
        const auto* diagnostic = std::getenv("KRINON_STITCH_GRAPH_STATS");
        diagnostics = false; // Factory returns legacy for graph-stats/path-shape.
    }
    ~DirectWorkspace() override {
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
    void reset() noexcept override { transfers.reset(); }
    void recordSingleWindowBound(bool skipped) noexcept {
        if (!diagnostics) return;
        ++se_bound_evaluated;
        se_bound_skipped += skipped;
    }
    void recordSingleWindowCapacityBlock() noexcept {
        if (diagnostics) ++se_bound_capacity_blocked;
    }
    void solve(TransitionEngine& engine) {
        using Clock = std::chrono::steady_clock;
        const bool timed = false;
        FinishedPath finished;
        const auto started = timed ? Clock::now() : Clock::time_point{};
        const auto& seeds = engine.window.seeds;
        const auto count = seeds.size();
        transfers.reset(); histories.reset(); extensions.reset(); transitions.reset();
        states.clear(); intern.clear(); pairs.clear();
        if(count<=2){
            results.reset(settings.common.alignTranscriptsPerWindowNmax);++windows_seen;
            initial.clear();
            for(std::uint32_t i=0;i<count;++i){initial.push_back(initialPath(engine.window,i));transfers.seed(initial.back());}
        // These graphs have no competing arrivals. They still use the same
        // successful edges and final policy, but need no label hash table.
        if (count <= 2) {
            if (sparse_single) for (std::size_t i = 0; i < count; ++i)
                states.push_back({initial[i], absent});
            const auto emit = [&](const PathState& path, std::initializer_list<std::uint32_t> chain) {
                const auto anchor = engine.window.last_anchor;
                if (anchor && *anchor > path.last_seed && path.counts.anchors == 0) return;
                ++finals;
                if (finish(path, engine, finished)) {
                    if (sparse_single) {
                        if (chain.size() == 1) finished.witness = *chain.begin();
                        else {
                            finished.witness = states.size();
                            states.push_back({path, *chain.begin()});
                        }
                    } else finished.seeds.assign(chain);
                    results.retain(std::move(finished), settings.common.outFilterMultimapScoreRange, mate_scores);
                } else ++rejected_finals;
            };
            if (count == 2) {
                if (sparse_single) {
                    PathState joined;
                    if(engine.join(initial[0],1,geometry(seeds[0],seeds[1]),joined)){transfers.chargeJoined(initial[0],joined);++expanded;++normal_edge_reuses;emit(joined,{0,1});}
                } else {
                    const auto pair = pairs.find(1);
                    if (pair != pairs.end()) { ++expanded; emit(transfers.apply(initial[0], pair->second, histories), {0, 1}); }
                }
            }
            emit(initial[0], {0});
            if (count == 2 && engine.window.last_anchor != 0) emit(initial[1], {1});
            results.complete();
            edges_seen += transfers.logicalEdges();
            peak_edges = std::max(peak_edges, std::uint64_t(transfers.logicalEdges()));
            peak_labels = std::max(peak_labels, std::uint64_t(states.size()));
            if (timed) {
                const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - started).count();
                finish_ns += elapsed;
                search_ns += elapsed;
            }
            return;
        }
        }
        if (sparse_single) {
            end_heads.assign(count, absent); end_tails.assign(count, absent);
            ++label_generation;
        } else {
            at_end.resize(count);
            for (auto& bucket : at_end) bucket.clear();
        }
        initial.clear(); initial.reserve(count);
        if (sparse_single) {
            success_edges.clear(); deferred_pairs.clear(); exceptional_edges.clear();
            success_begin.resize(count + 1); deferred_begin.resize(count + 1);
            previous_same_end.assign(count, absent);
        } else relations.resize(count * count);
        results.reset(settings.common.alignTranscriptsPerWindowNmax);
        ++windows_seen;
        for (std::uint32_t i = 0; i < count; ++i) {
            initial.push_back(initialPath(engine.window, i));
            transfers.seed(initial.back());
        }
        // Geometries are inputs, not graph edges. Failed joins allocate no edge
        // or placeholder. Context-dependent failures are retried for longer tails.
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
                const auto relation = geometry(seeds[i], seeds[j]);
                if (!sparse_single) relations[index] = relation;
                ++pairs_seen;
                if (sparse_single && relation.covered) {
                    if (initial[i].read_end == initial[j].read_end && initial[i].genome_end == initial[j].genome_end)
                        previous_same_end[j] = i;
                    continue;
                }
                if (previous != absent) {
                    while (reuse < reuse_end && success_edges[reuse].target < j) ++reuse;
                    if (reuse < reuse_end && success_edges[reuse].target == j &&
                        success_edges[reuse].domain.contains(initial[i].last.length)) {
                        const auto cached = success_edges[reuse];
                        const auto step = transfers.reuse(initial[i], cached.step);
                        success_edges.push_back({j, relation, step, cached.domain, cached.mismatch_delta});
                        ++same_end_reuses;
                        continue;
                    }
                }
                PathState next;
                TailDomain domain;
                if (!engine.join(initial[i], j, relation, next, sparse_single && count > 2 ? &domain : nullptr)) {
                    // Only splice/deletion selection can change when the open
                    // tail changes. These requests are not graph edges: an
                    // actual successful join is required before traversal.
                    const auto maximum_tail = std::min(initial[i].read_end, initial[i].genome_end) + 1;
                    if (sparse_single && !relation.covered &&
                        (domain.minimum > 1 || domain.maximum < maximum_tail))
                        deferred_pairs.push_back({j, relation, domain});
                    continue;
                }
                const auto step = transfers.record(initial[i], next, histories);
                if (sparse_single) success_edges.push_back({j, relation, step, domain, next.counts.mismatches});
                else pairs.emplace(index, step);
            }
        }
        if (sparse_single) {
            success_begin[count] = success_edges.size();
            deferred_begin[count] = deferred_pairs.size();
        }
        const auto built = timed ? Clock::now() : Clock::time_point{};
        if (timed) build_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(built - started).count();
        const auto record = [&](const PathState& path, std::uint64_t parent) {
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
                if (replace) { old.parent = parent; }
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
            states.push_back({path, parent});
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
            record(initial[i], absent);
            if (engine.window.last_anchor == i) break;
        }
        for (std::uint32_t i = 0; i < count; ++i) {
            std::size_t bucket_position = 0;
            for (auto id = sparse_single ? end_heads[i] : (at_end[i].empty() ? absent : at_end[i][0]);
                 id != absent;
                 id = sparse_single ? states[id].next_end :
                    (++bucket_position < at_end[i].size() ? at_end[i][bucket_position] : absent)) {
                // record() can reallocate states: never hold a reference across it.
                const auto node = states[id];
                const auto& path = node.path;
                const auto anchor = engine.window.last_anchor;
                if (!(anchor && *anchor > i && path.counts.anchors == 0)) {
                    const auto before = timed ? Clock::now() : Clock::time_point{};
                    ++finals;
                    if (finish(path, engine, finished)) {
                        if (sparse_single) finished.witness = id;
                        else finished.seeds = chain(id);
                        results.retain(std::move(finished), settings.common.outFilterMultimapScoreRange, mate_scores);
                    } else ++rejected_finals;
                    if (timed) finish_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - before).count();
                }
                const bool original_tail = path == initial[i];
                const auto expand = [&](std::uint32_t j, const Geometry& relation, const DirectStep* prepared,
                                        const TailDomain* domain = nullptr, std::uint64_t* exceptional_head = nullptr,
                                        std::uint64_t mismatch_delta = 0) {
                    if (anchor && j > *anchor && path.counts.anchors == 0) return;
                    if (relation.covered || path.blocks == block_capacity) return;
                    PathState next;
                    DirectStep step;
                    bool fresh = false;
                    if (sparse_single) {
                        if (domain->contains(path.last.length)) {
                            if (!prepared) return; // Same local failure; no edge exists.
                            if (path.counts.mismatches + mismatch_delta > engine.read.budget.mismatch_limit) {
                                ++normal_budget_rejections;
                                return;
                            }
                            ++normal_edge_reuses;
                            step = original_tail ? *prepared :
                                transfers.reuse(path, *prepared);
                        } else {
                            ++exception_requests;
                            const auto before = timed ? Clock::now() : Clock::time_point{};
                            const auto chosen = exceptionalStep(engine, path, j, relation, *exceptional_head, next, fresh);
                            if (timed) exception_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - before).count();
                            if (!chosen) return;
                            step = *chosen;
                        }
                    } else if (original_tail) {
                        if (!prepared) return;
                        step = *prepared;
                    } else {
                        if (!engine.join(path, j, relation, next)) return;
                        step = transfers.record(path, next, histories);
                    }
                    ++expanded;
                    if (fresh) record(next, id);
                    else record(transfers.apply(path, step, histories), id);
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
        results.complete();
        edges_seen += transfers.logicalEdges();
        peak_edges = std::max(peak_edges, std::uint64_t(transfers.logicalEdges()));
        peak_labels = std::max(peak_labels, std::uint64_t(states.size()));
        if (timed) search_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - built).count();
    }
    void solveExhaustive(TransitionEngine& engine) {
        transfers.reset(); histories.reset(); extensions.reset(); transitions.reset();
        results.reset(settings.common.alignTranscriptsPerWindowNmax);
        std::vector<FinishedPath> all;
        std::vector<std::uint32_t> selected;
        const auto visit = [&](auto&& self, const PathState& path) -> void {
            const auto anchor = engine.window.last_anchor;
            if (!(anchor && *anchor > path.last_seed && path.counts.anchors == 0)) {
                FinishedPath c;
                if (finish(path, engine, c)) { c.seeds = selected; all.push_back(std::move(c)); }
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
private:
    struct Node {
        PathState path;
        std::uint64_t parent, next_hash = absent, next_end = absent, hash = 0;
    };
    struct LabelSlot { std::uint64_t generation = 0, head = absent; };
    struct SuccessEdge {
        std::uint32_t target; Geometry relation; DirectStep step; TailDomain domain;
        std::uint64_t mismatch_delta = 0, exceptional_head = absent;
    };
    struct DeferredPair {
        std::uint32_t target; Geometry relation; TailDomain domain;
        std::uint64_t exceptional_head = absent;
    };
    struct ExceptionalEdge {
        DirectStep step; TailDomain domain;
        std::uint64_t mismatch_delta, next;
    };
#ifndef NDEBUG
    // Validation-only: fresh success / cached success / cached budget reject / fresh reject.
    std::array<std::uint64_t,4> debug_exception_facts{};
#endif
    std::optional<DirectStep> exceptionalStep(TransitionEngine& engine, const PathState& path,
        std::uint32_t target, const Geometry& relation, std::uint64_t& head,
        PathState& next, bool& fresh) {
        fresh = false;
        for (auto i = head; i != absent; i = exceptional_edges[i].next) {
            const auto& cached = exceptional_edges[i];
            if (!cached.domain.contains(path.last.length)) continue;
            ++exception_cache_hits;
            if (path.counts.mismatches + cached.mismatch_delta > engine.read.budget.mismatch_limit) {
#ifndef NDEBUG
                ++debug_exception_facts[2];
#endif
                return {};
            }
#ifndef NDEBUG
            ++debug_exception_facts[1];
#endif
            return transfers.reuse(path, cached.step);
        }
        ++exception_checks;
        TailDomain domain;
        if (!engine.join(path, target, relation, next, &domain)) {
#ifndef NDEBUG
            ++debug_exception_facts[3];
#endif
            return {};
        }
        const auto step = transfers.record(path, next, histories);
        const auto id = exceptional_edges.size();
        exceptional_edges.push_back({step, domain,
            next.counts.mismatches - path.counts.mismatches, head});
        head = id;
        fresh = true; // Only after descriptor/capacity/cache commits; next is complete.
#ifndef NDEBUG
        ++debug_exception_facts[0];
        assert(next == transfers.apply(path,step,histories)); // Complete state, not only score.
#endif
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
    std::size_t borrowedCount()const noexcept{return transfers.stored();}
    void clearBorrowed()noexcept{transfers.invalidateBorrowed();}
    std::array<std::uint64_t,4> reuseFacts()const{return {normal_edge_reuses,same_end_reuses,exception_cache_hits,exception_requests};}
#ifndef NDEBUG
    std::array<std::uint64_t,4> exceptionFacts()const{return debug_exception_facts;}
    std::array<std::uint64_t,4> exceptionSequenceForOracle(TransitionEngine& engine,const PathState& from,std::uint32_t target){
        const auto need=[](bool yes,const char* why){if(!yes)throw std::runtime_error(why);};
        const auto relation=geometry(engine.window.seeds[from.last_seed],engine.window.seeds[target]);
        std::uint64_t head=absent;bool fresh=true;PathState next=from;
        const auto first=exceptionalStep(engine,from,target,relation,head,next,fresh);
        need(first.has_value()&&fresh,"direct exception oracle fresh first arrival");
        PathState expected;TailDomain domain;
        need(engine.join(from,target,relation,expected,&domain)&&next==expected,"direct fresh complete join state");
        CompactTransitions prior;const auto oldstep=prior.record(from,expected,histories);
        StitchGraph graph;const auto graphstep=graph.record(from,expected,graph.seed(from),engine.window.seeds[target],histories);
        const auto equal=[&](const PathState& actual){
            const auto old=prior.apply(from,oldstep,histories),legacy=graph.follow(from,graphstep,histories);
            std::array<Segment,block_capacity> a,b,c;histories.unpack(actual,a);histories.unpack(old,b);histories.unpack(legacy,c);
            need(actual==expected&&actual==old&&actual==legacy&&std::equal(a.begin(),a.begin()+actual.blocks,b.begin())&&std::equal(a.begin(),a.begin()+actual.blocks,c.begin()),"direct exception old25/Graph full state and unpacked history");
        };
        equal(next);const auto accepted=next;
        fresh=true;next=from;const auto cached=exceptionalStep(engine,from,target,relation,head,next,fresh);
        need(cached.has_value()&&!fresh&&next==from,"direct cached result leaves fresh output untouched");equal(transfers.apply(from,*cached,histories));
        const auto delta=accepted.counts.mismatches-from.counts.mismatches;
        need(delta==1&&from.counts.mismatches==2&&engine.read.budget.mismatch_limit==3,"existing domain-cache mismatch fixture identity");
        auto over=from;++over.counts.mismatches;--over.counts.matches;over.score-=2;
        need(over.counts.mismatches<=engine.read.budget.mismatch_limit,"rejected predecessor itself remains within budget");
        fresh=true;next=from;const auto rejected=exceptionalStep(engine,over,target,relation,head,next,fresh);
        need(!rejected&&!fresh&&next==from,"cached cumulative mismatch rejection resets fresh and leaves output untouched");
        PathState rejectedExpected;need(!engine.join(over,target,relation,rejectedExpected,&domain),"independent join rejects same cumulative mismatch");
        std::uint64_t emptyHead=absent;fresh=true;next=from;const auto coldRejected=exceptionalStep(engine,over,target,relation,emptyHead,next,fresh);
        need(!coldRejected&&!fresh&&emptyHead==absent&&next==rejectedExpected,"fresh rejection complete state/flag/cache order");
        std::array<Segment,block_capacity> rejectedParts,expectedParts;histories.unpack(next,rejectedParts);histories.unpack(rejectedExpected,expectedParts);
        need(std::equal(rejectedParts.begin(),rejectedParts.begin()+next.blocks,expectedParts.begin()),"fresh rejection unpacked history unchanged");
        fresh=true;next=over;const auto recovered=exceptionalStep(engine,from,target,relation,head,next,fresh);
        need(recovered.has_value()&&!fresh&&next==over,"cached recovery after both rejection paths");equal(transfers.apply(from,*recovered,histories));
        need(debug_exception_facts==std::array<std::uint64_t,4>{1,2,1,1},"direct exception sequence exact production branch counts");
        transfers.invalidateBorrowed();return debug_exception_facts;
    }
#endif
    static std::size_t allocationBytes(std::size_t n) {
        const auto bytes = [](std::size_t n) {
            const auto seeds = std::min<std::size_t>(n, 16384);
            return sizeof(DirectWorkspace) + HistoryPool::bytes(n) + DirectTransitions::bytes(2 * n, seeds) +
                n * (sizeof(Node) + 2 * sizeof(LabelSlot) + sizeof(ExceptionalEdge)) +
                (n / 2) * (sizeof(SuccessEdge) + sizeof(DeferredPair)) +
                (n / 16) * sizeof(FinishedPath) +
                seeds * (sizeof(PathState) + 5 * sizeof(std::uint64_t) + 2 * sizeof(std::uint32_t)) + 16;
        };
        return bytes(n);
    }
    void preallocate(const WorkspaceBudget& budget) {
        // A bounded exact search reports exhaustion. It never drops a label or
        // allocates a larger buffer halfway through alignment.
        const auto available = !budget.scratch_bytes_max || budget.scratch_bytes_max == UINT64_MAX ?
            std::uint64_t(256) * 1024 * 1024 : budget.scratch_bytes_max;
        const auto bytes = [](std::size_t n) {
            const auto seeds = std::min<std::size_t>(n, 16384);
            return sizeof(DirectWorkspace) + HistoryPool::bytes(n) + DirectTransitions::bytes(2 * n, seeds) +
                n * (sizeof(Node) + 2 * sizeof(LabelSlot) + sizeof(ExceptionalEdge)) +
                (n / 2) * (sizeof(SuccessEdge) + sizeof(DeferredPair)) +
                (n / 16) * sizeof(FinishedPath) +
                seeds * (sizeof(PathState) + 5 * sizeof(std::uint64_t) + 2 * sizeof(std::uint32_t)) + 16;
        };
        std::size_t n = 1024;
        if (legacySingleWorkspaceBytes(n) > available) throw WorkspaceCapacity{};
        while (n < 1048576 && legacySingleWorkspaceBytes(n * 2) <= available) n *= 2;
        if(bytes(n)>legacySingleWorkspaceBytes(n))throw WorkspaceCapacity{};
        const auto seeds = std::min<std::size_t>(n, 16384);
        states.freeze(n); histories.preallocate(n); transfers.preallocate(2 * n, seeds);
        label_slots.resize(2 * n);
        success_edges.freeze(n / 2); deferred_pairs.freeze(n / 2); exceptional_edges.freeze(n);
        initial.freeze(seeds); previous_same_end.freeze(seeds);
        success_begin.freeze(seeds + 1); deferred_begin.freeze(seeds + 1);
        end_heads.freeze(seeds); end_tails.freeze(seeds);
        chain_left.freeze(seeds); chain_right.freeze(seeds);
        results.preallocate(n / 16, this, [](void* context, std::uint64_t a, std::uint64_t b) {
            return static_cast<DirectWorkspace*>(context)->chainBefore(a, b);
        });
    }
private:
    WorkspaceIdentity identity_;
    DirectTransitions transfers;
    WorkVector<Node> states;
    std::unordered_multimap<std::uint64_t, std::uint64_t> intern;
    std::unordered_map<std::size_t, DirectStep> pairs;
    std::vector<std::vector<std::uint64_t>> at_end;
    WorkVector<PathState> initial;
    std::vector<Geometry> relations;
    bool diagnostics = false;
    std::uint64_t se_bound_evaluated = 0, se_bound_skipped = 0, se_bound_capacity_blocked = 0;
    std::uint64_t windows_seen = 0, pairs_seen = 0, edges_seen = 0, expanded = 0, merged = 0;
    std::uint64_t finals = 0, rejected_finals = 0, peak_labels = 0, peak_edges = 0;
    std::uint64_t build_ns = 0, search_ns = 0, finish_ns = 0;
    std::uint64_t same_end_reuses = 0, normal_edge_reuses = 0, exception_requests = 0, exception_checks = 0;
    std::uint64_t exception_cache_hits = 0, exception_ns = 0, normal_budget_rejections = 0;
};

AlignmentCandidate deliver(const FinishedPath& path, CandidateId id,
    const AlignmentWindow& window, const MappingRead& read, const ReferenceMetadata& metadata) {
    AlignmentCandidate result{};
    result.id = id;
    result.window = window.id;
    result.chromosome = window.chromosome;
    result.orientation = window.orientation;
    const auto original = static_cast<unsigned>(window.orientation) ^ read.revert_strand;
    result.original_read_orientation = static_cast<Orientation>(original);
    if (path.mate >= 0) result.single_mate = static_cast<MateId>(path.mate);
    const auto& first = path.segments[0];
    result.read_start = ReadOffset{first.read};
    result.original_read_start = ReadOffset{original ? read.budget.legacy_Lread - first.read - path.mapped : first.read};
    result.read_length = path.mapped;
    result.genome_start = GenomeOffset{first.genome};
    result.genome_length = path.genome_length;
    result.chromosome_start = metadata.chromosomes[window.chromosome.value].start.value;
    result.blocks.reserve(path.blocks);
    result.boundaries.reserve(path.blocks - 1);
    for (unsigned i = 0; i < path.blocks; ++i) {
        const auto& segment = path.segments[i];
        result.blocks.push_back({ReadOffset{segment.read}, GenomeOffset{segment.genome}, segment.length,
            static_cast<MateId>(segment.mate), segment.junction == absent ? std::optional<JunctionId>{} : JunctionId{segment.junction}});
        if (i + 1 == path.blocks) continue;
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
    return result;
}

Status run(const MappingRead& read, const WindowBatch& windows, const ReferenceView& view,
    const GenomeReferenceData& reference, DirectWorkspace& scratch, CandidateSet& out, bool exhaustive = false) {
    out = CandidateSet{};
    out.generation = view.generation;
    out.markers = windows.markers;
    scratch.mate_scores = {};
    const auto& config = scratch.settings.common;
    // A discarded low-scoring window must not free capacity that the original
    // traversal would have consumed before reaching a later window.
    // Keep the cheap batch proof for the common case and the existing PE policy.
    // The exhaustive oracle must not share any window pruning with production.
    bool prune_windows = !exhaustive && scratch.bound_applicable &&
        windows.windows.size() <= scratch.bound_window_limit;
    const bool single_bound = !exhaustive && scratch.bound_applicable && read.mates.size() == 1;
    std::uint64_t remaining = single_bound && !prune_windows ?
        std::count_if(windows.windows.begin(), windows.windows.end(),
            [](const auto& window) { return window.alive && !window.seeds.empty(); }) : 0;
    for (const auto& window : windows.windows) {
        if (!window.alive || window.seeds.empty()) continue;
        if (config.alignTranscriptsPerWindowNmax >= config.alignTranscriptsPerReadNmax ||
            out.candidates.size() >= config.alignTranscriptsPerReadNmax - config.alignTranscriptsPerWindowNmax) {
            out.markers.diagnostics.push_back({Diagnostic::Level::Warning, Stage::Stitch, {}, {},
                "alignTranscriptsPerReadNmax", "remaining stitch windows were skipped"});
            break;
        }
        if (single_bound && !prune_windows) {
            // remaining includes this window. C + remaining * W < P proves
            // that even the unpruned suffix cannot reach the legacy stop rule.
            // Division avoids overflow; the capacity check above ensures C < P.
            if (config.alignTranscriptsPerWindowNmax && remaining <=
                (config.alignTranscriptsPerReadNmax - out.candidates.size() - 1) /
                    config.alignTranscriptsPerWindowNmax)
                prune_windows = true; // Valid for the entire remaining suffix.
            --remaining;
            if (!prune_windows && out.best) scratch.recordSingleWindowCapacityBlock();
        }
        if (prune_windows && out.best) {
            const auto threshold = std::int64_t(out.candidates[out.best->value].metrics.score) -
                std::max(0, config.outFilterMultimapScoreRange);
            const auto bound = windowScoreBound(reference, read, window, scratch.positive_sj_bonus, threshold);
            const bool skip = bound.maximum < threshold && bound.mates[0] <= scratch.mate_scores[0] &&
                bound.mates[1] <= scratch.mate_scores[1];
            if (single_bound) scratch.recordSingleWindowBound(skip);
            if (skip) continue;
        }
        TransitionEngine engine(reference, read, window, scratch.settings, scratch.histories, scratch.extensions, scratch.transitions);
        if (exhaustive) scratch.solveExhaustive(engine);
        else scratch.solve(engine);
        if (scratch.results.size() == 0) continue;
        WindowCandidates candidates{window.id, {}};
        candidates.ordered.reserve(scratch.results.size());
        for (std::size_t i = 0; i < scratch.results.size(); ++i) {
            const CandidateId id{out.candidates.size()};
            out.candidates.push_back(deliver(scratch.results[i], id, window, read, *view.metadata));
            candidates.ordered.push_back(id);
        }
        const auto first = candidates.ordered.front();
        const auto& candidate = out.candidates[first.value];
        if (!out.best || candidate.metrics.score > out.candidates[out.best->value].metrics.score ||
            (candidate.metrics.score == out.candidates[out.best->value].metrics.score &&
             candidate.genome_length < out.candidates[out.best->value].genome_length)) out.best = first;
        out.windows.push_back(std::move(candidates));
    }
    if (!out.best || out.candidates[out.best->value].metrics.score == 0) {
        out.best.reset(); out.windows.clear(); out.candidates.clear();
        out.markers.legacy_map_marker = 999903;
    }
    return std::monostate{};
}

class SingleStitcher final : public ISingleStitcher {
public:
    explicit SingleStitcher(std::shared_ptr<const GenomeReferenceData> reference) : reference_(std::move(reference)) {}
    std::string_view backendId() const noexcept override { return "krinon-compact-direct-single-stitch-v1"; }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const SingleStitchConfig& config, const ScoreConfig& score,
        const ReferenceView& reference, const CompatibilityLimits&, const WorkspaceBudget& budget) const override {
        Settings settings{config.common, score};
        settings.force[0] = config.force_end_extension;
        try {
            auto workspace = std::make_unique<DirectWorkspace>(std::string(reference.semantic_id),
                std::move(settings), std::string(backendId()), true);
            workspace->preallocate(budget);
            return std::unique_ptr<StageWorkspace>(std::move(workspace));
        } catch (const WorkspaceCapacity&) {
            return Failure{ErrorKind::Capacity, Stage::Stitch, {}, 1, "SE stitching workspace budget is too small"};
        } catch (const std::bad_alloc&) {
            return Failure{ErrorKind::Capacity, Stage::Stitch, {}, 1, "cannot preallocate SE stitching workspace"};
        }
    }
    Status stitchSingle(const SingleMappingRead& read, const WindowBatch& windows, const ReferenceView& view,
        const SingleStitchConfig&, const ScoreConfig&, StageWorkspace& workspace, CandidateSet& out) const override {
        auto& scratch=static_cast<DirectWorkspace&>(workspace);
        // Descriptors borrow only for this call, including empty input and all
        // exception/Failure exits. History and owned output keep their old lifetime.
        struct ClearBorrowed { DirectWorkspace& value; ~ClearBorrowed(){value.clearBorrowed();} } clear{scratch};
        try {
            return run(read.view(), windows, view, *reference_, scratch, out);
        } catch (const WorkspaceCapacity&) {
            out = CandidateSet{};
            return Failure{ErrorKind::Capacity, Stage::Stitch, {}, 1,
                "SE stitching preallocated workspace exhausted; increase scratch_bytes_max"};
        }
    }
private:
    std::shared_ptr<const GenomeReferenceData> reference_;
};

 } // namespace
std::optional<std::array<std::uint64_t,4>> compactDirectReuseFactsForOracle(const StageWorkspace& base){const auto* w=dynamic_cast<const DirectWorkspace*>(&base);return w?std::optional(w->reuseFacts()):std::nullopt;}
#ifndef NDEBUG
std::optional<std::array<std::uint64_t,4>> compactDirectExceptionFactsForOracle(const StageWorkspace& base){const auto* w=dynamic_cast<const DirectWorkspace*>(&base);return w?std::optional(w->exceptionFacts()):std::nullopt;}
std::array<std::uint64_t,4> compactDirectExceptionSequenceForOracle(TransitionEngine& source,const PathState& path,std::uint32_t target){
    DirectWorkspace workspace("direct-exception-oracle",source.settings,"krinon-compact-direct-single-stitch-v1",true);
    workspace.preallocate({legacySingleWorkspaceBytes(1024),128});workspace.histories.reset();workspace.extensions.reset();workspace.transitions.reset();
    // Rebuild the prefix in this owner's pool; never transfer a bare history ID.
    std::array<Segment,block_capacity> parts;source.histories.unpack(path,parts);auto from=path;from.history=absent;
    for(unsigned i=0;i+1<path.blocks;++i)from.history=workspace.histories.append(from.history,parts[i]);
    TransitionEngine engine(source.reference,source.read,source.window,workspace.settings,workspace.histories,workspace.extensions,workspace.transitions);
    return workspace.exceptionSequenceForOracle(engine,from,target);
}
#endif
std::optional<std::size_t> compactDirectBorrowedForOracle(const StageWorkspace& base){const auto* w=dynamic_cast<const DirectWorkspace*>(&base);return w?std::optional(w->borrowedCount()):std::nullopt;}
std::size_t compactDirectSingleWorkspaceBytes(std::size_t n){return DirectWorkspace::allocationBytes(n);}
std::optional<std::array<Score,2>> compactDirectMateScoresForOracle(const StageWorkspace& base){
 const auto* w=dynamic_cast<const DirectWorkspace*>(&base);return w?std::optional(w->mate_scores):std::nullopt;
}
} // namespace krinon_stitch

Result<std::shared_ptr<const ISingleStitcher>> makeKrinonCompactDirectSingleStitcher(ReferenceLease reference) {
#if KRINON_ENABLE_PATH_SHAPE
    return makeKrinonSingleStitcher(std::move(reference));
#endif
    const auto* stats=std::getenv("KRINON_STITCH_GRAPH_STATS");
    if(stats&&std::string_view(stats)=="1")return makeKrinonSingleStitcher(std::move(reference));
    const auto initialized = krinon_stitch::splice_scan::initialize();
    if (const auto* failure = std::get_if<Failure>(&initialized)) return *failure;
    const auto match_initialized = krinon_stitch::match_run::initialize();
    if (const auto* failure = std::get_if<Failure>(&match_initialized)) return *failure;
    return std::shared_ptr<const ISingleStitcher>(std::make_shared<krinon_stitch::SingleStitcher>(
        std::static_pointer_cast<const GenomeReferenceData>(std::move(reference))));
}

} // namespace krinon::star2711b
