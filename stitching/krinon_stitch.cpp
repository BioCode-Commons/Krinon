#include "krinon_stitch.hpp"
#include "krinon_state.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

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
};

bool finish(const PathState& path, TransitionEngine& engine, FinishedPath& result) {
    const auto& config = engine.settings.common;
    const auto length = engine.read.budget.legacy_Lread;
    if (path.read_end == 0) return false;
    result = FinishedPath{};
    result.blocks = path.blocks;
    result.counts = path.counts;
    result.score = path.score;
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

class WindowResults {
public:
    void reset(std::size_t capacity) {
        maximum = capacity;
        count = 0;
        storage.resize(capacity + 1);
        ordered.resize(capacity + 1);
        std::iota(ordered.begin(), ordered.end(), 0);
    }
    void retain(const FinishedPath& candidate, Score range, std::array<Score, 2>& mate_scores) {
        if (candidate.mate >= 0) mate_scores[candidate.mate] = std::max(mate_scores[candidate.mate], candidate.score);
        const auto best = count ? storage[ordered[0]].score : 0;
        if (candidate.score + range < best &&
            !(candidate.mate >= 0 && candidate.score + range >= mate_scores[candidate.mate])) return;
        std::size_t position = 0;
        while (position < count) {
            const auto& old = storage[ordered[position]];
            const auto shared = overlap(candidate, old);
            if (candidate.mapped == shared && candidate.score < old.score) return;
            if (old.mapped != shared) { ++position; continue; }
            const auto free = ordered[position];
            std::move(ordered.begin() + position + 1, ordered.begin() + count, ordered.begin() + position);
            ordered[--count] = free;
        }
        position = 0;
        while (position < count) {
            const auto& old = storage[ordered[position]];
            if (candidate.score > old.score ||
                (candidate.score == old.score && candidate.genome_length < old.genome_length)) break;
            ++position;
        }
        const auto slot = ordered[count];
        std::move_backward(ordered.begin() + position, ordered.begin() + count, ordered.begin() + count + 1);
        ordered[position] = slot;
        storage[slot] = candidate;
        count += count < maximum;
    }
    const FinishedPath& operator[](std::size_t position) const { return storage[ordered[position]]; }
    std::size_t size() const { return count; }
private:
    std::size_t count = 0, maximum = 0;
    std::vector<FinishedPath> storage;
    std::vector<std::size_t> ordered;
};

class DpWorkspace final : public StageWorkspace {
public:
    DpWorkspace(std::string reference, Settings settings, std::string backend)
        : settings(std::move(settings)), identity_{std::move(backend), 1, std::move(reference)} {
        bound_applicable = scoreBoundApplicable(this->settings.score);
        positive_sj_bonus = std::max(0, this->settings.score.sjdbScore);
        const auto& common = this->settings.common;
        bound_window_limit = common.alignTranscriptsPerWindowNmax && common.alignTranscriptsPerReadNmax ?
            (common.alignTranscriptsPerReadNmax - 1) / common.alignTranscriptsPerWindowNmax : 0;
    }
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override {}
    void solve(TransitionEngine& engine) {
        const auto& seeds = engine.window.seeds;
        const auto count = seeds.size();
        histories.reset();
        extensions.reset();
        transitions.reset();
        const auto initial = [&](std::uint32_t i) {
            const auto& seed = seeds[i];
            PathState path;
            path.last = {seed.read_start.value, seed.genome_start.value, seed.length,
                         seed.sjdb.encoded(), static_cast<unsigned>(seed.mate), {}};
            path.first_read = path.last.read;
            path.first_genome = path.last.genome;
            path.read_end = path.last.read + path.last.length - 1;
            path.genome_end = path.last.genome + path.last.length - 1;
            path.first_seed = path.last_seed = i;
            path.blocks = 1;
            path.score = static_cast<Score>(seed.length);
            path.counts.matches = seed.length;
            path.counts.unique = seed.repeat_count == 1;
            path.counts.anchors = seed.anchor || engine.window.last_anchor == i;
            return path;
        };
        const auto emit = [&](const PathState& path) {
            const auto anchor = engine.window.last_anchor;
            if (anchor && *anchor > path.last_seed && path.counts.anchors == 0) return;
            FinishedPath finished;
            if (finish(path, engine, finished)) results.retain(finished,
                settings.common.outFilterMultimapScoreRange, mate_scores);
        };
        results.reset(settings.common.alignTranscriptsPerWindowNmax);
        // The one- and two-seed DP grids have no competing predecessor states.
        if (count <= 2) {
            const auto first = initial(0);
            if (count == 2) {
                PathState combined;
                if (engine.join(first, 1, geometry(seeds[0], seeds[1]), combined)) emit(combined);
            }
            emit(first);
            if (count == 2 && engine.window.last_anchor != 0) emit(initial(1));
            return;
        }
        states.clear(); roots.clear();
        cells.assign(count * count, {});
        relations.resize(count * count);
        for (std::size_t first = 0; first < count; ++first)
            for (std::size_t last = first + 1; last < count; ++last)
                relations[first * count + last] = geometry(seeds[first], seeds[last]);
        const auto record = [&](Cell& cell, const PathState& path, std::uint64_t parent) {
            const auto id = std::uint64_t(states.size());
            states.push_back({path});
            if (cell.best == absent || path.score > states[cell.best].path.score) cell.best = id;
            if (parent != absent) {
                auto& previous = states[parent];
                if (previous.last_child == absent) previous.first_child = id;
                else states[previous.last_child].next_sibling = id;
                previous.last_child = id;
            }
            return id;
        };
        for (std::uint32_t i = 0; i < count; ++i) {
            auto& cell = cells[i * count + i];
            cell.begin = states.size();
            roots.push_back(record(cell, initial(i), absent));
            cell.end = states.size();
            if (engine.window.last_anchor == i) break;
        }
        // Finish each start/end cell in increasing span order. Its predecessor
        // cells are complete, so all alternatives occupy one contiguous range.
        // Each successful path gets its own node; there is no state lookup.
        const auto anchor = engine.window.last_anchor;
        for (std::size_t span = 1; span < count; ++span) {
            for (std::size_t first = 0; first < roots.size() && first + span < count; ++first) {
                const auto last = first + span;
                auto& cell = cells[first * count + last];
                cell.begin = states.size();
                for (std::size_t previous = first; previous < last; ++previous) {
                    const auto& source = cells[first * count + previous];
                    if (source.best == absent) continue;
                    const auto connect = [&](std::uint64_t id) {
                        const auto& path = states[id].path;
                        if (anchor && last > *anchor && path.counts.anchors == 0) return;
                        PathState candidate;
                        if (engine.join(path, static_cast<std::uint32_t>(last),
                                        relations[previous * count + last], candidate))
                            record(cell, candidate, id);
                    };
                    connect(source.best);
                    for (auto id = source.begin; id < source.end; ++id)
                        if (id != source.best) connect(id);
                }
                cell.end = states.size();
            }
        }
        // For a fixed parent, increasing cell span appends children in seed
        // order. Replay includes each child before emitting its parent, keeping
        // candidate ties and capacity effects independent of DP evaluation order.
        stack.clear();
        for (auto root : roots) {
            stack.push_back({root, states[root].first_child});
            while (!stack.empty()) {
                auto& frame = stack.back();
                const auto& node = states[frame.state];
                if (frame.next != absent) {
                    const auto child = frame.next;
                    frame.next = states[child].next_sibling;
                    stack.push_back({child, states[child].first_child});
                    continue;
                }
                const auto& path = node.path;
                emit(path);
                stack.pop_back();
            }
        }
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
        std::uint64_t first_child = absent, last_child = absent, next_sibling = absent;
    };
    struct Cell { std::uint64_t begin = 0, end = 0, best = absent; };
    struct Frame { std::uint64_t state, next; };
    WorkspaceIdentity identity_;
    std::vector<Node> states;
    std::vector<Cell> cells;
    std::vector<std::uint64_t> roots;
    std::vector<Geometry> relations;
    std::vector<Frame> stack;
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
    const GenomeReferenceData& reference, DpWorkspace& scratch, CandidateSet& out) {
    out = CandidateSet{};
    out.generation = view.generation;
    out.markers = windows.markers;
    scratch.mate_scores = {};
    const auto& config = scratch.settings.common;
    // A discarded low-scoring window must not free capacity that the original
    // traversal would have consumed before reaching a later window.
    const bool prune_windows = scratch.bound_applicable && windows.windows.size() <= scratch.bound_window_limit;
    for (const auto& window : windows.windows) {
        if (!window.alive || window.seeds.empty()) continue;
        if (config.alignTranscriptsPerWindowNmax >= config.alignTranscriptsPerReadNmax ||
            out.candidates.size() >= config.alignTranscriptsPerReadNmax - config.alignTranscriptsPerWindowNmax) {
            out.markers.diagnostics.push_back({Diagnostic::Level::Warning, Stage::Stitch, {}, {},
                "alignTranscriptsPerReadNmax", "remaining stitch windows were skipped"});
            break;
        }
        if (prune_windows && out.best) {
            const auto threshold = std::int64_t(out.candidates[out.best->value].metrics.score) -
                std::max(0, config.outFilterMultimapScoreRange);
            const auto bound = windowScoreBound(reference, read, window, scratch.positive_sj_bonus, threshold);
            if (bound.maximum < threshold && bound.mates[0] <= scratch.mate_scores[0] &&
                bound.mates[1] <= scratch.mate_scores[1]) continue;
        }
        TransitionEngine engine(reference, read, window, scratch.settings, scratch.histories, scratch.extensions, scratch.transitions);
        scratch.solve(engine);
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
    std::string_view backendId() const noexcept override { return "krinon-single-stitch-v1"; }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const SingleStitchConfig& config, const ScoreConfig& score,
        const ReferenceView& reference, const CompatibilityLimits&, const WorkspaceBudget&) const override {
        Settings settings{config.common, score};
        settings.force[0] = config.force_end_extension;
        return std::unique_ptr<StageWorkspace>(std::make_unique<DpWorkspace>(std::string(reference.semantic_id),
            std::move(settings), std::string(backendId())));
    }
    Status stitchSingle(const SingleMappingRead& read, const WindowBatch& windows, const ReferenceView& view,
        const SingleStitchConfig&, const ScoreConfig&, StageWorkspace& workspace, CandidateSet& out) const override {
        return run(read.view(), windows, view, *reference_, static_cast<DpWorkspace&>(workspace), out);
    }
private:
    std::shared_ptr<const GenomeReferenceData> reference_;
};

class PairedStitcher final : public IPairedStitcher {
public:
    explicit PairedStitcher(std::shared_ptr<const GenomeReferenceData> reference) : reference_(std::move(reference)) {}
    std::string_view backendId() const noexcept override { return "krinon-paired-stitch-v1"; }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const PairedStitchConfig& config, const ScoreConfig& score,
        const ReferenceView& reference, const CompatibilityLimits&, const WorkspaceBudget&) const override {
        Settings settings{config.common, score, config.force_end_extension, config.alignMatesGapMax, config.protrusion_bases_max};
        return std::unique_ptr<StageWorkspace>(std::make_unique<DpWorkspace>(std::string(reference.semantic_id),
            std::move(settings), std::string(backendId())));
    }
    Status stitchPair(const PairedMappingRead& read, const WindowBatch& windows, const ReferenceView& view,
        const PairedStitchConfig&, const ScoreConfig&, StageWorkspace& workspace, CandidateSet& out) const override {
        return run(read.view(), windows, view, *reference_, static_cast<DpWorkspace&>(workspace), out);
    }
private:
    std::shared_ptr<const GenomeReferenceData> reference_;
};

} // namespace
} // namespace krinon_stitch

Result<std::shared_ptr<const ISingleStitcher>> makeKrinonSingleStitcher(ReferenceLease reference) {
    return std::shared_ptr<const ISingleStitcher>(std::make_shared<krinon_stitch::SingleStitcher>(
        std::static_pointer_cast<const GenomeReferenceData>(std::move(reference))));
}
Result<std::shared_ptr<const IPairedStitcher>> makeKrinonPairedStitcher(ReferenceLease reference) {
    return std::shared_ptr<const IPairedStitcher>(std::make_shared<krinon_stitch::PairedStitcher>(
        std::static_pointer_cast<const GenomeReferenceData>(std::move(reference))));
}

} // namespace krinon::star2711b
