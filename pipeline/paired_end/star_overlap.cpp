#include "overlap.hpp"
#include "../../reference/genome.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

// STAR 2.7.11b: ReadAlign_peOverlapMergeMap.cpp, SequenceFuns.cpp,
// and Transcript_alignScore.cpp, adapted to candidate IDs and module workspaces.
namespace krinon::star2711b {
namespace {

// STAR SequenceFuns.cpp::localSearchNisMM divides by matches. Bound the
// mismatch count using the longest possible overlap, then verify the exact
// ratio on survivors. Roundoff near an integral bound must not reject a tie.
std::size_t mismatchLimit(std::size_t length, double ratio) {
    auto limit = static_cast<std::size_t>(length * (ratio / (1.0 + ratio)));
    while (limit + 1 < length && double(limit + 1) / double(length - limit - 1) <= ratio)
        ++limit;
    return limit;
}

std::size_t overlapStart(std::span<const BaseCode> x, std::span<const BaseCode> y,
                         std::size_t minimum, double ratio, std::size_t limit) {
    std::size_t best = x.size(), best_matches = 0, best_mismatches = 0;
    for (std::size_t start = 0; start < x.size(); ++start) {
        const auto length = std::min(y.size(), x.size() - start);
        // A shorter overlap can still win by tying the match count with
        // fewer errors. Only stop at the minimum if no start qualified.
        if (length < (best_matches ? best_matches : minimum)) break;
        // Two disjoint, unequal words guarantee at least two errors. A
        // surviving offset still needs base checks because N never matches N.
        if (limit <= 1 && length >= 8 && std::memcmp(x.data() + start, y.data(), 4) &&
            std::memcmp(x.data() + start + 4, y.data() + 4, 4))
            continue;
        std::size_t mismatches = 0;
        for (std::size_t i = 0; i < length; ++i) {
            if ((x[start + i] != y[i] || y[i] > BaseCode::T) && ++mismatches > limit) break;
        }
        if (mismatches > limit) continue;
        const auto matches = length - mismatches;
        if ((matches > best_matches || (matches == best_matches && mismatches < best_mismatches)) &&
            double(mismatches) / double(matches) <= ratio) {
            best = start;
            best_matches = matches;
            best_mismatches = mismatches;
            if (!mismatches) break;
        }
    }
    return best;
}

#ifdef KRINON_KEEP_MERGED_RESCORE
void rescoreBases(AlignmentCandidate& candidate, const MappingRead& read,
                  std::span<const BaseCode> genome) {
    auto& metrics = candidate.metrics;
    metrics.score = 0;
    metrics.matches = 0;
    metrics.mismatches = 0;
    const auto& bases =
        read.encoded[candidate.original_read_orientation == Orientation::Forward ? 0 : 2];
    for (const auto& block : candidate.blocks)
        for (std::size_t i = 0; i < block.length; ++i) {
            const auto r = bases[block.read_start.value + i],
                       g = genome[block.genome_start.value + i];
            if (r > BaseCode::T || g > BaseCode::T) continue;
            if (r == g) {
                ++metrics.score;
                ++metrics.matches;
            } else {
                --metrics.score;
                ++metrics.mismatches;
            }
        }
}
#else
// Combine the scores at shared reference positions. The mates
// may disagree, including one or both being N, so keep both observations.
template<bool Shared>
void scoreRun(AlignmentMetrics& metrics, const BaseCode* genome, const BaseCode* first,
              std::size_t length, const BaseCode* second = nullptr) {
    std::uint64_t comparable = 0, matches = 0;
    std::size_t i = 0;
    for (; i < length; ++i) {
        const auto g = genome[i], a = first[i];
        const bool valid = g <= BaseCode::T && a <= BaseCode::T;
        const bool same = valid && g == a;
        comparable += valid;
        matches += same;
        if constexpr (Shared) {
            const auto b = second[i];
            if (a == b) {
                comparable += valid;
                matches += same;
            } else {
                const bool other = g <= BaseCode::T && b <= BaseCode::T;
                comparable += other;
                matches += other && g == b;
            }
        }
    }
    metrics.matches += matches;
    metrics.mismatches += comparable - matches;
}
#endif

void scoreBoundaries(AlignmentCandidate& candidate, const ScoreConfig& config) {
    auto& metrics = candidate.metrics;
    for (std::size_t i = 0; i < candidate.boundaries.size(); ++i) {
        const auto& boundary = candidate.boundaries[i];
        const auto& a = candidate.blocks[i];
        const auto& b = candidate.blocks[i + 1];
        if (boundary.annotation == 1) {
            metrics.score += config.sjdbScore;
            continue;
        }
        switch (boundary.kind) {
        case BoundaryKind::MateGap:
            break;
        case BoundaryKind::Insertion:
            metrics.score +=
                Score(b.read_start.value - a.read_start.value - a.length) * config.scoreInsBase +
                config.scoreInsOpen;
            break;
        case BoundaryKind::Deletion:
            metrics.score += Score(b.genome_start.value - a.genome_start.value - a.length) *
                                 config.scoreDelBase +
                             config.scoreDelOpen;
            break;
        case BoundaryKind::Intron:
            metrics.score += config.scoreGap;
            switch (boundary.motif) {
            case Motif::Noncanonical:
                metrics.score += config.scoreGapNoncan;
                break;
            case Motif::GC_AG:
            case Motif::CT_GC:
                metrics.score += config.scoreGapGCAG;
                break;
            case Motif::AT_AC:
            case Motif::GT_AT:
                metrics.score += config.scoreGapATAC;
                break;
            default:
                break;
            }
            break;
        }
    }
    if (config.scoreGenomicLengthLog2scale != 0) {
        const auto& last = candidate.blocks.back();
        const auto length = std::max<std::uint64_t>(
            1, last.genome_start.value + last.length - candidate.blocks.front().genome_start.value);
        metrics.score +=
            Score(std::ceil(std::log2(double(length)) * config.scoreGenomicLengthLog2scale - 0.5));
    }
}

// Transcript::peOverlapSEtoPE, including its scalar-field assignments.
AlignmentCandidate project(const AlignmentCandidate& source, const MappingRead& pair,
                           const std::array<std::uint64_t, 2>& starts, std::uint64_t merged_length,
                           std::uint64_t max_blocks, std::span<const BaseCode> genome) {
    AlignmentCandidate result{};
    result.blocks.reserve(source.blocks.size() * 2);
    result.boundaries.reserve(source.blocks.size() * 2);
    result.window = source.window;
    result.chromosome = source.chromosome;
    result.orientation = source.orientation;
    result.original_read_orientation = source.original_read_orientation;
    result.genome_start = source.genome_start;
    result.genome_length = source.genome_length;
    result.chromosome_start = source.chromosome_start;
    result.metrics = source.metrics;
    result.metrics.extension_length = 0;
    result.metrics.deletion_bases = source.metrics.deletion_count; // STAR assigns lDel=t.nDel here.
    result.metrics.has_splice =
        false; // STAR copies motif counts, leaving sjYes at its initial value.
    auto begin = starts;
    const auto strand = static_cast<unsigned>(source.orientation);
    const std::array<std::uint64_t, 2> lengths{pair.mates[strand].clipped_length,
                                               pair.mates[1 - strand].clipped_length};
    if (strand) {
        for (unsigned m = 0; m < 2; ++m)
            begin[m] = merged_length - pair.mates[m].clipped_length - begin[m];
        std::swap(begin[0], begin[1]);
    }
    const AlignmentBoundary mate_gap{
        BoundaryKind::MateGap, Motif::Noncanonical, 0, Strand::Unknown, 0, 0};
#ifndef KRINON_KEEP_MERGED_RESCORE
    const auto* bases = pair.encoded[source.original_read_orientation == Orientation::Forward ? 0 : 2].data();
    const auto shared_begin = std::max(begin[0], begin[1]);
    const auto shared_end = std::min(begin[0] + lengths[0], begin[1] + lengths[1]);
    result.metrics.matches = result.metrics.mismatches = 0;
    // Reject over-limit projections before touching any reference bases.
    if (source.blocks.size() > max_blocks / 2) {
        std::size_t count = 0;
        for (const auto& block : source.blocks)
            for (unsigned m = 0; m < 2; ++m) {
                const auto lo = std::max(begin[m], block.read_start.value);
                const auto hi = std::min(begin[m] + lengths[m], block.read_start.value + block.length);
                if (lo < hi && ++count > max_blocks) return result;
            }
    }
#endif
    for (unsigned mate = 0; mate < 2; ++mate) {
        const auto end = begin[mate] + lengths[mate];
        for (std::size_t i = 0; i < source.blocks.size(); ++i) {
            const auto& block = source.blocks[i];
            const auto left = std::max(begin[mate], block.read_start.value);
            const auto right = std::min(end, block.read_start.value + block.length);
            if (left >= right) continue;
            result.blocks.push_back(
                {ReadOffset{left - begin[mate] + (mate ? lengths[0] + 1 : 0)},
                 GenomeOffset{block.genome_start.value + left - block.read_start.value},
                 right - left, static_cast<MateId>(mate ? 1 - strand : strand), block.sjdb});
            result.boundaries.push_back(i < source.boundaries.size() ? source.boundaries[i]
                                                                     : mate_gap);
#ifdef KRINON_KEEP_MERGED_RESCORE
            if (result.blocks.size() > max_blocks) {
                result.blocks.clear();
                return result;
            }
#else
            const auto& slice = result.blocks.back();
            result.read_length += slice.length;
            const auto* g = genome.data() + slice.genome_start.value;
            const auto* r = bases + slice.read_start.value;
            const auto lo = std::max(left, shared_begin), hi = std::min(right, shared_end);
            if (lo >= hi) {
                scoreRun<false>(result.metrics, g, r, slice.length);
                continue;
            }
            // Keep mate-major output. The first pass scores the common
            // interval for both mates. The second only scores exclusive ends.
            if (left < lo) scoreRun<false>(result.metrics, g, r, lo - left);
            if (!mate) {
                const auto* second = bases + lengths[0] + 1 + (lo - begin[1]);
                scoreRun<true>(result.metrics, g + (lo - left), r + (lo - left), hi - lo, second);
            }
            if (hi < right)
                scoreRun<false>(result.metrics, g + (hi - left), r + (hi - left), right - hi);
#endif
        }
        if (!result.boundaries.empty()) result.boundaries.back() = mate_gap;
    }
    if (result.blocks.empty()) return result;
    result.boundaries.pop_back();
#ifdef KRINON_KEEP_MERGED_RESCORE
    for (const auto& block : result.blocks)
        result.read_length += block.length;
    rescoreBases(result, pair, genome);
#else
    result.metrics.score = Score(result.metrics.matches) - Score(result.metrics.mismatches);
#endif
    result.metrics.mapped_length = result.read_length;
    result.read_start = result.blocks.front().read_start;
    result.original_read_start =
        ReadOffset{result.original_read_orientation == Orientation::Forward
                       ? result.read_start.value
                       : pair.budget.legacy_Lread - result.read_start.value - result.read_length};
    return result;
}

// The stitcher decides which SE paths survive. Project each retained window
// in that order, then choose its head using paired scores with strict ties.
class PairedProjection final : public ISingleWindowSink {
public:
    PairedProjection(const MappingRead& pair, const std::array<std::uint64_t, 2>& starts,
                     std::uint64_t length, std::uint64_t max_blocks,
                     std::span<const BaseCode> genome, const ScoreConfig& score)
        : pair_(pair), starts_(starts), length_(length), max_blocks_(max_blocks),
          genome_(genome), score_(score) {}

    void accept(const AlignmentCandidate& source, std::size_t index, std::size_t count) override {
        if (index == 0) {
            current_ = WindowCandidates{source.window, {}};
            current_.ordered.reserve(count);
        }
        auto candidate = project(source, pair_, starts_, length_, max_blocks_, genome_);
        auto& ordered = current_.ordered;
        if (!candidate.blocks.empty()) {
            scoreBoundaries(candidate, score_);
            candidate.id = CandidateId{converted.candidates.size()};
            ordered.push_back(candidate.id);
            converted.candidates.push_back(std::move(candidate));
            if (pairedScore(ordered.back()) > pairedScore(ordered.front()))
                std::swap(ordered.back(), ordered.front());
        }
        if (index + 1 != count || ordered.empty()) return;
        const auto best = ordered.front();
        if (!converted.best || pairedScore(best) > pairedScore(*converted.best))
            converted.best = best;
        converted.windows.push_back(std::move(current_));
    }

    CandidateSet converted{};

private:
    Score pairedScore(CandidateId id) const { return converted.candidates[id.value].metrics.score; }
    const MappingRead& pair_;
    const std::array<std::uint64_t, 2>& starts_;
    std::uint64_t length_, max_blocks_;
    std::span<const BaseCode> genome_;
    const ScoreConfig& score_;
    WindowCandidates current_{};
};

class OverlapWorkspace final : public StageWorkspace {
public:
    explicit OverlapWorkspace(std::unique_ptr<StageWorkspace> mapper, std::uint64_t blocks)
        : mapper(std::move(mapper)), max_blocks(blocks) {}
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override { mapper->reset(); }
    std::unique_ptr<StageWorkspace> mapper;
    std::uint64_t max_blocks;
#ifdef KRINON_KEEP_MERGED_BATCH
    CandidateSet merged_candidates;
#endif

private:
    WorkspaceIdentity identity_{"star2711b-paired-overlap", 1, {}};
};

class StarPairedOverlap final : public IPairedOverlapRefiner {
public:
    explicit StarPairedOverlap(std::shared_ptr<const GenomeReferenceData> reference)
        : reference_(std::move(reference)) {}
    bool canRefineBeforePairMapping() const noexcept override { return true; }
    std::string_view backendId() const noexcept override { return "star2711b-paired-overlap"; }
    Result<std::unique_ptr<StageWorkspace>>
    createWorkspace(const OverlapConfig&, const ISingleCandidateMapper& mapper,
                    const CompatibilityLimits& limits,
                    const WorkspaceBudget& budget) const override {
        auto made = mapper.createWorkspace(budget);
        if (auto* failure = std::get_if<Failure>(&made)) return *failure;
        return std::unique_ptr<StageWorkspace>(std::make_unique<OverlapWorkspace>(
            std::get<std::unique_ptr<StageWorkspace>>(std::move(made)), limits.max_blocks));
    }
    Status refinePair(const PairedMappingRead& input, const ReferenceView& view,
                      const OverlapConfig& config, const ScoreConfig& score,
                      const ISingleCandidateMapper& mapper, StageWorkspace& workspace,
                      CandidateSet& candidates, OverlapState& out) const override {
        out = {};
        out.attempted = true;
        const auto& pair = input.view();
        const auto n0 = pair.mates[0].clipped_length, n1 = pair.mates[1].clipped_length;
        const auto bases = std::span<const BaseCode>(pair.encoded[0]);
        const auto first = bases.first(n0), second = bases.subspan(n0 + 1, n1);
        const auto max_length = std::min(n0, n1);
        const auto minimum = config.peOverlapNbasesMin;
        if (max_length < minimum) return std::monostate{};
        const auto limit = mismatchLimit(max_length, config.peOverlapMMp);
        const auto s1 = overlapStart(first, second, minimum, config.peOverlapMMp, limit);
        const auto o1 = std::min(n1, n0 - s1);
        // Equal overlap lengths favor mate 1 leading. The reverse search
        // only matters if it could strictly exceed the first length.
        const auto s0 = o1 == max_length ? n1
                                         : overlapStart(second, first, std::max(minimum, o1 + 1),
                                                        config.peOverlapMMp, limit);
        const auto o0 = std::min(n0, n1 - s0);
        const auto overlap = std::max(o0, o1);
        if (overlap < config.peOverlapNbasesMin || overlap == 0) return std::monostate{};
        out.overlapping_bases = overlap;
        out.mate_starts_in_merged =
            o1 >= o0 ? std::array<std::uint64_t, 2>{0, s1} : std::array<std::uint64_t, 2>{s0, 0};
        MappingRead merged{};
        merged.fragment = pair.fragment;
        merged.revert_strand = pair.revert_strand;
        auto& sequence = merged.encoded[0];
        sequence.reserve(n0 + n1 - overlap);
        const auto leading = o1 >= o0 ? first : second, trailing = o1 >= o0 ? second : first;
        sequence.insert(sequence.end(), leading.begin(), leading.end());
        sequence.insert(sequence.end(), trailing.begin() + overlap, trailing.end());
        const auto length = sequence.size();
        merged.mates.push_back({length, length, {}, {ReadOffset{0}, ReadOffset{length}}, false});
        merged.budget = {pair.budget.mismatch_limit, length,
                         pair.budget.legacy_original_pair_length, length};
        merged.encoded[1].reserve(length);
        for (auto b : sequence)
            merged.encoded[1].push_back(
                b <= BaseCode::T ? static_cast<BaseCode>(static_cast<unsigned>(b) ^ 3) : b);
        merged.encoded[2].assign(merged.encoded[1].rbegin(), merged.encoded[1].rend());
        auto& scratch = static_cast<OverlapWorkspace&>(workspace);
        PairedProjection projection(pair, out.mate_starts_in_merged, length,
                                    scratch.max_blocks, reference_->starGenome(), score);
        const auto single = SingleMappingRead::fromPrepared(std::move(merged));
#ifdef KRINON_KEEP_MERGED_BATCH
        auto& mapped = scratch.merged_candidates;
        auto status = mapper.mapSingle(single, *scratch.mapper, mapped);
        if (std::holds_alternative<Failure>(status)) return status;
        if (mapped.windows.empty()) return std::monostate{};
        projection.replay(mapped);
#else
        bool mapped = false;
        auto status = mapper.mapSingleTo(single, *scratch.mapper, projection, mapped);
        if (std::holds_alternative<Failure>(status)) return status;
        if (!mapped) return std::monostate{};
#endif
        const auto old_score = candidates.best
                                   ? candidates.candidates[candidates.best->value].metrics.score
                                   : Score(0);
        auto& converted = projection.converted;
        converted.generation = view.generation;
        converted.markers = std::move(candidates.markers);
        // STAR replaces the candidates even when the new score is lower;
        // peOv.yes records the score comparison, not whether to restore PE.
        out.replaced = true;
        out.accepted = converted.best &&
                       old_score <= converted.candidates[converted.best->value].metrics.score;
        candidates = std::move(converted);
        return std::monostate{};
    }

private:
    std::shared_ptr<const GenomeReferenceData> reference_;
};
} // namespace
Result<std::shared_ptr<const IPairedOverlapRefiner>>
makeStarPairedOverlapRefiner(ReferenceLease reference) {
    auto concrete = std::dynamic_pointer_cast<const GenomeReferenceData>(reference);
    if (!concrete)
        return Failure{
            ErrorKind::Config, Stage::Plan, {}, 1, "paired overlap needs a genome reference"};
    return std::shared_ptr<const IPairedOverlapRefiner>(
        std::make_shared<StarPairedOverlap>(std::move(concrete)));
}
} // namespace krinon::star2711b
