#pragma once

#include "config.hpp"
#include "candidate.hpp"
#include "../reference/genome.hpp"
#include "../reads/model.hpp"
#include "../window/model.hpp"
#include <array>
#include <limits>

namespace krinon::star2711b::krinon_stitch {

inline constexpr std::uint64_t absent = std::numeric_limits<std::uint64_t>::max();
inline constexpr unsigned block_capacity = 20;

struct WindowScoreBound {
    std::int64_t maximum = 0;
    std::array<std::int64_t, 2> mates{};
};
bool scoreBoundApplicable(const ScoreConfig&);
// Returning an unbounded result once stop_at is reached avoids unnecessary
// extension scans when this window cannot be discarded by its score bound.
WindowScoreBound windowScoreBound(const GenomeReferenceData&, const MappingRead&,
    const AlignmentWindow&, Score positive_sj_bonus,
    std::int64_t stop_at = std::numeric_limits<std::int64_t>::max());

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
    std::uint64_t read_end = 0, genome_end = 0;
    std::uint32_t first_seed = 0, last_seed = 0, blocks = 0;
    Score score = 0;
    bool operator==(const PathState&) const = default;
};

std::uint64_t hashSegment(const Segment&);

class HistoryPool {
public:
    void reset() { nodes.clear(); ++generation; }
    std::uint64_t append(std::uint64_t parent, const Segment& segment);
    void unpack(const PathState&, std::array<Segment, block_capacity>&) const;
private:
    struct Node { std::uint64_t parent; Segment segment; std::uint64_t hash; };
    struct Slot { std::uint64_t generation = 0, node = 0; };
    std::vector<Node> nodes;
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
    std::uint64_t generation = 0;
private:
    std::array<Entry, 2048> entries{};
};
struct Settings {
    StitchCommonConfig common;
    ScoreConfig score;
    std::array<std::array<bool, 2>, 2> force{};
    std::uint64_t mate_gap = 0, protrusion = 0;
};
struct Geometry {
    std::uint64_t read = 0, genome = 0, length = 0;
    int read_gap = 0, genome_gap = 0;
    bool covered = false;
};
Geometry geometry(const WindowSeed&, const WindowSeed&);

struct SegmentTransitionKey {
    std::uint32_t first = 0, second = 0;
    std::uint64_t last_length = 0;
    bool operator==(const SegmentTransitionKey&) const = default;
};
struct SegmentTransition {
    Segment former, latter;
    Counts added;
    Score score = 0;
    bool accepted = false, opens_block = false;
};
class TransitionCache {
public:
    struct Entry { std::uint64_t generation = 0; SegmentTransitionKey key; SegmentTransition value; };
    void reset() { ++generation; }
    Entry& slot(const SegmentTransitionKey& key) {
        std::uint64_t hash = key.first;
        mix(hash, key.second); mix(hash, key.last_length);
        return entries[hash % entries.size()];
    }
    std::uint64_t generation = 0;
private:
    std::array<Entry, 512> entries{};
};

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
    bool join(const PathState&, std::uint32_t next, const Geometry&, PathState&);
    const GenomeReferenceData& reference;
    const MappingRead& read;
    const AlignmentWindow& window;
    const Settings& settings;
    HistoryPool& histories;
    ExtensionCache& extensions;
    TransitionCache& transitions;
    std::span<const BaseCode> sequence, genome;
private:
    bool sameMate(PathState&, const WindowSeed&, const Geometry&, Segment& completed, bool& opens_block);
    bool crossMate(PathState&, const WindowSeed&);
    void append(PathState&, const Segment&);
};

} // namespace krinon::star2711b::krinon_stitch
