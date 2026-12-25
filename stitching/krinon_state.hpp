#pragma once

#include "config.hpp"
#include "junction_filter.hpp"
#include "candidate.hpp"
#include "../reference/genome.hpp"
#include "../reads/model.hpp"
#include "../window/model.hpp"
#include <array>
#include <limits>
#include <unordered_map>

namespace krinon::star2711b::krinon_stitch {

inline constexpr std::uint64_t absent = std::numeric_limits<std::uint64_t>::max();
inline constexpr unsigned block_capacity = 20;

// Internal storage can grow for the legacy paired path, or be frozen once
// when a single-end workspace is created. Exhaustion never truncates search.
struct WorkspaceCapacity {};
template<class T> class WorkVector : public std::vector<T> {
    using Base = std::vector<T>;
    bool fixed_ = false;
    void check(std::size_t n) const { if (fixed_ && n > Base::capacity()) throw WorkspaceCapacity{}; }
public:
    using Base::Base;
    void freeze(std::size_t n) { Base::reserve(n); fixed_ = true; }
    void reserve(std::size_t n) { check(n); if (!fixed_) Base::reserve(n); }
    void resize(std::size_t n) { check(n); Base::resize(n); }
    void assign(std::size_t n, const T& value) { check(n); Base::assign(n, value); }
    void push_back(const T& value) { check(Base::size() + 1); Base::push_back(value); }
    void push_back(T&& value) { check(Base::size() + 1); Base::push_back(std::move(value)); }
};

// Exact classification of the six legacy motifs. Unknown/spacer bases are
// noncanonical; testing the combined high bits avoids four separate branches.
inline unsigned spliceMotif(BaseCode a, BaseCode b, BaseCode c, BaseCode d) noexcept {
    static constexpr auto table = [] {
        std::array<unsigned char, 256> result{};
        result[(2 << 6) | (3 << 4) | (0 << 2) | 2] = 1;
        result[(1 << 6) | (3 << 4) | (0 << 2) | 1] = 2;
        result[(2 << 6) | (1 << 4) | (0 << 2) | 2] = 3;
        result[(1 << 6) | (3 << 4) | (2 << 2) | 1] = 4;
        result[(0 << 6) | (3 << 4) | (0 << 2) | 1] = 5;
        result[(2 << 6) | (3 << 4) | (0 << 2) | 3] = 6;
        return result;
    }();
    const auto aa = static_cast<unsigned>(a), bb = static_cast<unsigned>(b);
    const auto cc = static_cast<unsigned>(c), dd = static_cast<unsigned>(d);
    return (aa | bb | cc | dd) < 4 ? table[(aa << 6) | (bb << 4) | (cc << 2) | dd] : 0;
}

struct WindowScoreBound {
    std::int64_t maximum = 0;
    std::array<std::int64_t, 2> mates{};
};
struct SeedLinks {
    // Bit j in next[i] permits i -> j. starts and finishes use the same
    // window-local seed indices. Only windows with at most 64 seeds qualify.
    std::uint64_t next[64], starts, finishes;
};
// Short-read scoring only (insertion open and base costs both -2).
std::uint64_t viableSeeds(const GenomeReferenceData&, const MappingRead&,
    const AlignmentWindow&, Score positive_sj_bonus, std::int64_t required, SeedLinks&);
bool scoreBoundApplicable(const ScoreConfig&);
// Returning an unbounded result once stop_at is reached avoids unnecessary
// extension scans when this window cannot be discarded by its score bound.
WindowScoreBound windowScoreBound(const GenomeReferenceData&, const MappingRead&,
    const AlignmentWindow&, Score positive_sj_bonus,
    std::int64_t stop_at = std::numeric_limits<std::int64_t>::max(),
    const std::array<Score, 2>* mate_scores = nullptr);
WindowScoreBound pairedWindowScoreBound(const GenomeReferenceData&, const MappingRead&,
    const AlignmentWindow&, Score positive_sj_bonus, std::int64_t stop_at,
    const std::array<Score, 2>* mate_scores, const JunctionFilter*);

inline void mix(std::uint64_t& value, std::uint64_t part) noexcept {
    value ^= part + 0x9e3779b97f4a7c15ULL + (value << 6) + (value >> 2);
}

struct Boundary {
    int code = 0;
    unsigned annotation = 0, strand = 0;
    std::uint64_t left = 0, right = 0;
    bool operator==(const Boundary&) const = default;
};
struct Segment {
    std::uint64_t read = 0, genome = 0, length = 0, junction = absent;
    unsigned mate = 0;
    Boundary following;
    bool operator==(const Segment&) const = default;
};
struct Counts {
    std::uint64_t matches = 0, mismatches = 0, gaps = 0, gap_bases = 0;
    std::uint64_t deletions = 0, deletion_bases = 0, insertions = 0, insertion_bases = 0;
    std::uint64_t unique = 0, anchors = 0;
    bool operator==(const Counts&) const = default;
};
struct PathState {
    Segment last;
    Counts counts;
    std::uint64_t history = absent, first_read = 0, first_genome = 0;
    std::uint64_t read_end = 0, genome_end = 0; // Inclusive ends of the open tail.
    std::uint32_t first_seed = 0, last_seed = 0, blocks = 0;
    Score score = 0;
    bool operator==(const PathState&) const = default;
};

std::uint64_t hashSegment(const Segment&);

class HistoryPool {
public:
    void reset(bool merge_equal = true) {
        nodes.clear();
        ++generation;
        intern = merge_equal;
    }
    void preallocate(std::size_t capacity) {
        nodes.freeze(capacity);
        slots.resize(capacity * 2); // capacity is a power of two
    }
    static std::size_t bytes(std::size_t capacity) { return capacity * (sizeof(Node) + 2 * sizeof(Slot)); }
    std::uint64_t append(std::uint64_t parent, const Segment& segment);
    const Segment& closedBlock(const PathState& child) const { return nodes[child.history].segment; }
    // Only after reset(false): direct children never share a history node.
    void popDirect() { nodes.pop_back(); }
    void unpack(const PathState&, std::array<Segment, block_capacity>&) const;
private:
    struct Node { std::uint64_t parent; Segment segment; std::uint64_t hash; };
    struct Slot { std::uint64_t generation = 0, node = 0; };
    bool intern = true;
    WorkVector<Node> nodes;
    std::vector<Slot> slots = std::vector<Slot>(256);
    std::uint64_t generation = 0;
};

struct ExtensionKey {
    std::uint64_t read, genome, length, previous_length, previous_mismatches;
    int step;
    bool forced;
    bool operator==(const ExtensionKey&) const = default;
};
struct Extension {
    std::uint64_t length = 0, matches = 0, mismatches = 0;
    Score score = 0;
    bool performed = false;
};
class ExtensionCache {
public:
    void reset() { ++generation; }
    struct Entry { std::uint64_t generation = 0; ExtensionKey key{}; Extension value; };
    Entry& slot(const ExtensionKey&);
    std::uint64_t generation = 0, hits = 0, misses = 0;
    bool collect_stats = true;
private:
    std::array<Entry, 2048> entries{};
};
struct Settings {
    StitchCommonConfig common;
    ScoreConfig score;
    std::array<std::array<bool, 2>, 2> force{};
    std::uint64_t mate_gap = 0, protrusion = 0;
    std::shared_ptr<const JunctionFilter> junction_filter{};
    bool join_collinear_seeds = true;
    bool selected_alignments_only = false;
};
struct Geometry {
    std::uint64_t read = 0, genome = 0, length = 0;
    int read_gap = 0, genome_gap = 0;
    bool covered = false;
};
Geometry geometry(const WindowSeed&, const WindowSeed&);

// A same-mate transfer is reusable while changing only the open tail's start/length
// within this interval. Outside it, the uncommon path must run the kernel.
struct TailDomain {
    std::uint64_t minimum = 1, maximum = absent;
    bool contains(std::uint64_t length) const noexcept { return length >= minimum && length <= maximum; }
};

struct SegmentTransitionKey {
    std::uint32_t first = 0, second = 0;
    Segment tail;
    bool operator==(const SegmentTransitionKey&) const = default;
};
struct SegmentTransition {
    Segment former, latter;
    Counts added;
    Score score = 0;
    bool opens_block = false;
    bool failed = false;
};
class TransitionCache {
public:
    struct Entry { std::uint64_t generation = 0; SegmentTransitionKey key; SegmentTransition value; };
    bool cache_failures = false;
    bool collect_stats = true;
    void reset(bool remember_failures = false) {
        ++generation;
        cache_failures = remember_failures;
    }
    Entry& slot(const SegmentTransitionKey& key) {
        std::uint64_t hash = key.first;
        mix(hash, key.second); mix(hash, key.tail.length); // equality still checks the complete tail
        return entries[hash % entries.size()];
    }
    std::uint64_t generation = 0, hits = 0, misses = 0;
private:
    std::array<Entry, 512> entries{};
};

// A port is a coordinate identity, never a seed identity. Equal positions
// within the same bipartite class are the same node, regardless of provenance.
struct SeedPort {
    std::uint64_t key = 0;
    bool isEnd() const noexcept { return key & 1; }
    bool operator==(const SeedPort&) const = default;
};
struct ExonEdge {
    SeedPort from, to;
    Segment segment;
    std::uint64_t predecessor = absent; // shared seed-chain witness for a merge
    Score score = 0;                    // complete contribution of this step
    Counts added;
    std::uint64_t read_end = 0, genome_end = 0;
};
struct ConnectorEdge {
    SeedPort from, to;
    Boundary boundary;
    Segment former, latter;
    Counts added;
    Score score = 0; // join delta minus the target seed's initial score
};
struct GraphStep {
    std::uint64_t exon = absent, connector = absent;
    std::uint32_t target_seed = 0; // edge/path bookkeeping, not node identity
#ifndef NDEBUG
    std::uint64_t context = 0;
#endif
};
class StitchGraph {
public:
    void reset() { exons.clear(); connectors.clear(); overflow_nodes.clear(); }
    void preallocate(std::size_t edges, std::size_t seeds) {
        exons.freeze(edges); connectors.freeze(edges); overflow_nodes.freeze(2 * seeds);
    }
    static std::size_t bytes(std::size_t edges, std::size_t seeds) {
        return edges * (sizeof(ExonEdge) + sizeof(ConnectorEdge)) + 2 * seeds * sizeof(Coordinate);
    }
    std::uint64_t seed(const PathState& path);
    // Called ONLY after join succeeded for the actual path context.
    GraphStep record(const PathState& from, const PathState& to,
                     std::uint64_t predecessor, const WindowSeed& target,
                     const HistoryPool& histories, std::uint64_t target_exon = absent);
    PathState follow(const PathState&, const GraphStep&, HistoryPool&) const;
    GraphStep rebase(const PathState&, std::uint64_t prototype_length,
                     const GraphStep&, std::uint64_t predecessor);
    WorkVector<ExonEdge> exons;
    WorkVector<ConnectorEdge> connectors;
private:
    struct Coordinate { std::uint64_t read, genome; bool end; };
    SeedPort port(std::uint64_t read, std::uint64_t genome, bool end);
    WorkVector<Coordinate> overflow_nodes;
};

std::uint64_t hashPath(const PathState&);
PathState initialPath(const AlignmentWindow&, std::uint32_t);

class TransitionEngine {
public:
    TransitionEngine(const GenomeReferenceData& reference, const MappingRead& read,
        const AlignmentWindow& window, const Settings& settings,
        HistoryPool& histories, ExtensionCache& extensions, TransitionCache& transitions)
        : reference(reference), read(read), window(window), settings(settings),
          histories(histories), extensions(extensions), transitions(transitions),
          sequence(read.encoded[(static_cast<unsigned>(window.orientation) ^ read.revert_strand) ? 2 : 0]),
          genome(reference.starGenome()) {}
    Extension extend(const ExtensionKey&);
    Extension extendUncached(const ExtensionKey&) const;
    bool join(const PathState&, std::uint32_t next, const Geometry&, PathState&, TailDomain* = nullptr);
    const GenomeReferenceData& reference;
    const MappingRead& read;
    const AlignmentWindow& window;
    const Settings& settings;
    HistoryPool& histories;
    ExtensionCache& extensions;
    TransitionCache& transitions;
    std::span<const BaseCode> sequence, genome;
private:
    bool sameMate(PathState&, const WindowSeed&, const Geometry&, Segment& completed, bool& opens_block,
                  TailDomain* = nullptr);
    bool crossMate(PathState&, const WindowSeed&);
    void append(PathState&, const Segment&);
};

// Remaining scores for paths that end on the current mate (single) or
// may also cross the spacer (any). Each excludes the current seed's score.
struct PairedPathBounds {
#ifdef KRINON_KEEP_LOOSE_PAIRED_BOUNDS
    static constexpr bool tight = false;
#else
    static constexpr bool tight = true;
#endif
    struct Point {
        std::int64_t left, right, single, any, arrival;
        std::int64_t read_end, genome_end, length;
        unsigned mate;
#ifndef KRINON_KEEP_PAIRED_EDGE_BONUS
        Score bonus;
#endif
    };
    Point points[64];
    std::int64_t reward, range, insertion_open, insertion_base;
    std::int64_t maximum_arrival[2];
    std::uint64_t mate_mask[2];
    void build(const TransitionEngine&, const std::uint64_t* successors);

    std::int64_t gain(const Point& a, const Point& b) const {
        // A mate change extends both inner flanks independently. On the
        // same mate a gap can score at most one point per new aligned base
        // plus one junction reward, and an insertion consumes no reference.
        if (a.mate != b.mate) return a.right + b.left + b.length;
        const auto dr = b.read_end - a.read_end, dg = b.genome_end - a.genome_end;
#ifdef KRINON_KEEP_PAIRED_EDGE_BONUS
        if (dg >= dr) return dr + (dg > dr ? reward : 0);
#else
        if (dg >= dr) return dr + (dg > dr ? a.bonus : 0);
#endif
        // The annotated shortcut requires a positive genomic gap with
        // adjacent read bases. Every dg < dr transfer pays for an insertion.
        if constexpr (!tight) return dg;
        const auto penalty = insertion_open + (dr - dg) * insertion_base;
        return penalty >= std::numeric_limits<Score>::min() ? dg + penalty : dg;
    }

    std::uint64_t viableSuccessors(const PathState& path, std::uint64_t bits, Score best) const {
        const auto required = std::int64_t(best) - range;
        const auto other = path.last.mate ^ 1;
        if (required > 0 && (bits & mate_mask[other])) {
            const auto prefix = path.score + points[path.first_seed].left + points[path.last_seed].right;
            if (prefix + maximum_arrival[other] < required) bits &= ~mate_mask[other];
        }
        return bits;
    }

    template<bool finish>
    bool discard(const PathState& path, unsigned target, Score best,
                 const std::array<Score, 2>& mates, bool selected_only) const {
        const auto required = std::int64_t(best) - range;
        if (required <= 0) return false; // genomic length adjustment may clamp the score to zero
        const auto& first = points[path.first_seed];
        const auto& next = points[target];
        if constexpr (!finish && tight) {
            const auto& last = points[path.last_seed];
            if (last.mate != next.mate)
                return path.score + first.left + last.right + next.arrival < required;
        }
        const auto prefix = path.score + first.left +
            (finish ? next.right : gain(points[path.last_seed], next));
        if (prefix + (finish ? 0 : next.any) >= required) return false;
        if (selected_only || first.mate != next.mate) return true;
        // A single mate has a second eligibility threshold. With a
        // nonnegative range this also protects every mate-score update.
        const auto mate_required = std::int64_t(mates[first.mate]) - range;
        return mate_required > 0 && prefix + (finish ? 0 : next.single) < mate_required;
    }
};

// Internal small-window reference used by exhaustive correctness tests. It
// enumerates seed subsets independently of graph construction and interning.
Status exhaustiveReference(const MappingRead&, const WindowBatch&, const ReferenceView&,
                           const GenomeReferenceData&, const Settings&, CandidateSet&);

} // namespace krinon::star2711b::krinon_stitch
