#include "krinon_state.hpp"

#include <algorithm>
#include <bit>

namespace krinon::star2711b::krinon_stitch {
namespace {

template<int step>
Score extensionPeak(std::span<const BaseCode> read, std::span<const BaseCode> genome,
    std::uint64_t read_start, std::uint64_t genome_start, std::uint64_t length, std::int64_t minimum_peak) {
    Score score = 0, best = 0;
    for (std::uint64_t i = 0; i < length; ++i) {
        const auto base = genome[genome_start + step * i];
        if (base == BaseCode::GenomePadding) break;
        const auto query = read[read_start + step * i];
        if (static_cast<unsigned>(base) < 4 && static_cast<unsigned>(query) < 4) {
            score += base == query ? 1 : -1;
            best = std::max(best, score);
        }
        // Even an all-match remainder cannot improve the aggregate endpoint.
        if (std::int64_t(score) + std::int64_t(length - i - 1) <= std::max<std::int64_t>(best, minimum_peak)) break;
    }
    return best;
}

// A finite-threshold singleton needs only a safe upper bound when it cannot
// reach the threshold. Otherwise return the exact flank peak as usual.
template<int step>
std::int64_t extensionPeakBelow(std::span<const BaseCode> read, std::span<const BaseCode> genome,
    std::uint64_t read_start, std::uint64_t genome_start, std::uint64_t length,
    std::int64_t minimum_peak) {
    std::int64_t score = 0, best = 0;
    for (std::uint64_t i = 0; i < length; ++i) {
        const auto base = genome[genome_start + step * i];
        if (base == BaseCode::GenomePadding) break;
        const auto query = read[read_start + step * i];
        if (static_cast<unsigned>(base) < 4 && static_cast<unsigned>(query) < 4) {
            score += base == query ? 1 : -1;
            best = std::max(best, score);
        }
        const auto upper = std::max(best, score + std::int64_t(length - i - 1));
        if (upper < minimum_peak) return upper;
        if (upper == best) break;
    }
    return best;
}

// An annotated join looks up a donor on the predecessor's diagonal within
// this mate. Synthetic links can bypass the lookup. Keep their bonus, and
// also keep it when the seed cannot be placed reliably on this mate.
bool possibleSeedStart(const JunctionFilter& filter, const MappingRead& read,
    const WindowSeed& seed, std::uint64_t begin, std::uint64_t end, bool has_successor) {
    const auto r = seed.read_start.value, g = seed.genome_start.value;
    if (seed.sjdb || !seed.length || r < begin || r >= end || seed.length > end - r ||
        end > read.budget.legacy_Lread || end - begin != read.mates[static_cast<unsigned>(seed.mate)].clipped_length)
        return true;
    // The last donor coordinate is g + (end - r). possibleStart handles
    // underflow at the other end and reads longer than its two-group limit.
    return has_successor && (g > absent - (end - r) || filter.possibleStart(r - begin, g, end - begin));
}

} // namespace

void PairedPathBounds::build(const TransitionEngine& engine, const std::uint64_t* successors) {
    const auto& seeds = engine.window.seeds;
    const auto& read = engine.read;
    const auto reverse = static_cast<unsigned>(engine.window.orientation) ^ read.revert_strand;
    reward = std::max(0, engine.settings.score.sjdbScore);
    range = engine.settings.common.outFilterMultimapScoreRange;
    insertion_open = engine.settings.score.scoreInsOpen;
    insertion_base = engine.settings.score.scoreInsBase;
    mate_mask[0] = mate_mask[1] = 0;
    maximum_arrival[0] = maximum_arrival[1] = 0;
    for (auto i = seeds.size(); i-- > 0;) {
        const auto& seed = seeds[i];
        auto& point = points[i];
        point.mate = static_cast<unsigned>(seed.mate);
        const auto interval = read.mates[point.mate].combined_forward_interval;
        const auto begin = reverse ? read.budget.legacy_Lread - interval.end.value : interval.begin.value;
        const auto end = reverse ? read.budget.legacy_Lread - interval.begin.value : interval.end.value;
        const auto r = seed.read_start.value, g = seed.genome_start.value;
        const auto re = r + seed.length, ge = g + seed.length;
        point.read_end = re;
        point.genome_end = ge;
        point.length = seed.length;
        point.left = extensionPeak<-1>(engine.sequence, engine.genome, r - 1, g - 1, std::min(r - begin, g), 0);
        point.right = extensionPeak<1>(engine.sequence, engine.genome, re, ge,
            std::min(end - re, engine.genome.size() - ge), 0);
        // Stopping here can still earn the full right flank. Otherwise
        // use the best remaining gain, ignoring mismatches and anchors.
        point.single = point.any = point.right;
        auto bits = successors[i];
        if constexpr (tight) bits &= mate_mask[point.mate];
#ifndef KRINON_KEEP_PAIRED_EDGE_BONUS
        point.bonus = reward;
        const auto& filter = engine.settings.junction_filter;
        if (tight && bits && reward && filter && !possibleSeedStart(*filter, read, seed, begin, end, true))
            point.bonus = 0;
#endif
        for (; bits; bits &= bits - 1) {
            const auto& next = points[std::countr_zero(bits)];
            const auto delta = gain(point, next);
            point.any = std::max(point.any, delta + next.any);
            if (point.mate == next.mate)
                point.single = std::max(point.single, delta + next.single);
        }
        if constexpr (tight) {
            // All later seeds on the opposite mate are possible successors.
            // Each contributes its left flank, seed and best remaining gain.
            point.any = std::max(point.any, point.right + maximum_arrival[point.mate ^ 1]);
            point.arrival = point.left + point.length + point.any;
            maximum_arrival[point.mate] = std::max(maximum_arrival[point.mate], point.arrival);
            mate_mask[point.mate] |= std::uint64_t{1} << i;
        }
    }
}

// For an alignment starting at i and ending at j, even a perfect interior
// cannot earn more than end[j]-start[i] base points. Include the best
// independent extensions on both ends and overestimate every junction.
// Requiring *both* ends to be reachable distinguishes many repeats that
// otherwise get credit for opposite ends of two incompatible chains.
std::uint64_t viableSeeds(const GenomeReferenceData& reference, const MappingRead& read,
    const AlignmentWindow& window, Score reward, std::int64_t required, SeedLinks& links) {
    const auto& seeds = window.seeds;
    const auto n = seeds.size();
    const auto length = read.budget.legacy_Lread;
    const auto reverse = static_cast<unsigned>(window.orientation) ^ read.revert_strand;
    const auto& bases = read.encoded[reverse ? 2 : 0];
    const auto genome = reference.starGenome();

    std::uint64_t r[64], g[64], after[64];
    std::int64_t left[64], right[64], end_only[64];
    const auto floor = required - std::int64_t(reward) * std::int64_t(std::min<std::size_t>(n, block_capacity) - 1);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& s = seeds[i];
        const auto a = s.read_start.value, b = s.genome_start.value;
        r[i] = a + s.length;
        g[i] = b + s.length;
        // Stop scanning when the remaining bases cannot meet even the
        // optimistic end requirement. A partial scan returns an upper bound.
        left[i] = extensionPeakBelow<-1>(bases, genome, a - 1, b - 1, std::min(a, b),
            floor - std::int64_t(length - a)) - std::int64_t(a);
        right[i] = extensionPeakBelow<1>(bases, genome, r[i], g[i],
            std::min(length - r[i], genome.size() - g[i]), floor - std::int64_t(r[i])) + std::int64_t(r[i]);
    }
    // When less reference than query is consumed, the difference is
    // an insertion. With the short-read scoring it loses one base point
    // and costs two penalty points per inserted base plus two to open.
    const auto gain = [&](std::size_t i, std::size_t j) -> std::int64_t {
        const auto dr = r[j] - r[i], dg = g[j] - g[i];
        return dg < dr ? -2 - 3 * std::int64_t(dr - dg) : reward;
    };
    std::uint64_t starts = 0, finishes = 0;
    for (std::size_t i = n; i-- > 0;) {
        std::uint64_t mask = 0;
        end_only[i] = right[i];
        for (auto j = i + 1; j < n; ++j) {
            if (r[j] <= r[i] || g[j] <= g[i] || g[j] - g[i] == r[j] - r[i]) continue;
            mask |= std::uint64_t{1} << j;
            right[i] = std::max(right[i], right[j] + gain(i, j));
        }
        if (left[i] + right[i] >= required) starts |= std::uint64_t{1} << i;
        after[i] = mask;
    }
    std::uint64_t keep = 0;
    for (std::size_t i = 0; i < n; ++i) {
        links.next[i] = 0;
        if (left[i] + right[i] < required) continue;
        keep |= std::uint64_t{1} << i;
        if (left[i] + end_only[i] >= required) finishes |= std::uint64_t{1} << i;
        for (auto bits = after[i]; bits; bits &= bits - 1) {
            const auto j = std::countr_zero(bits);
            const auto prefix = left[i] + gain(i, j);
            if (prefix + right[j] < required) continue;
            links.next[i] |= std::uint64_t{1} << j;
            left[j] = std::max(left[j], prefix);
        }
    }
    links.starts = starts;
    links.finishes = finishes;
    return keep;
}

bool scoreBoundApplicable(const ScoreConfig& score) {
    return score.scoreGap <= 0 && score.scoreGapNoncan <= 0 && score.scoreGapGCAG <= 0 &&
        score.scoreGapATAC <= 0 && score.scoreDelOpen <= 0 && score.scoreDelBase <= 0 &&
        score.scoreInsOpen <= 0 && score.scoreInsBase <= 0 && score.scoreGenomicLengthLog2scale <= 0;
}

static bool possiblePairedStart(const JunctionFilter& filter, const MappingRead& read,
    const AlignmentWindow& window, const std::array<std::uint64_t, 2>& begin,
    const std::array<std::uint64_t, 2>& end) {
    unsigned later = 0;
    for (auto it = window.seeds.rbegin(); it != window.seeds.rend(); ++it) {
        const auto m = static_cast<unsigned>(it->mate);
        const auto bit = 1u << m;
        if (possibleSeedStart(filter, read, *it, begin[m], end[m], later & bit)) return true;
        later |= bit;
    }
    return false;
}

template<bool check_starts>
static WindowScoreBound scoreBound(const GenomeReferenceData& reference, const MappingRead& read,
    const AlignmentWindow& window, Score positive_sj_bonus, std::int64_t stop_at,
    const std::array<Score, 2>* mate_scores, const JunctionFilter* filter) {
    const auto reverse = static_cast<unsigned>(window.orientation) ^ read.revert_strand;
    const auto& sequence = read.encoded[reverse ? 2 : 0];
    const auto genome = reference.starGenome();
    std::array<std::uint64_t, 2> begin{}, end{}, counts{};
    for (unsigned mate = 0; mate < read.mates.size(); ++mate) {
        const auto range = read.mates[mate].combined_forward_interval;
        begin[mate] = reverse ? read.budget.legacy_Lread - range.end.value : range.begin.value;
        end[mate] = reverse ? read.budget.legacy_Lread - range.begin.value : range.end.value;
    }
    // A one-mate window can be skipped only when it is below the
    // global threshold AND cannot improve this mate's best score.
    const auto one_mate_limit = [&](unsigned mate) {
        return mate_scores ? std::min(stop_at, std::int64_t((*mate_scores)[mate]) + 1) : stop_at;
    };
    if ((read.mates.size() == 1 || mate_scores) && window.seeds.size() == 1 &&
        stop_at != std::numeric_limits<std::int64_t>::max()) {
        const auto& seed = window.seeds.front();
        const auto mate = static_cast<unsigned>(seed.mate);
        stop_at = one_mate_limit(mate);
        const auto length = std::int64_t(seed.length);
        WindowScoreBound result;
        const auto complete = [&](std::int64_t upper) {
            result.maximum = upper;
            result.mates[mate] = upper;
            return result;
        };
        // Preserve the generic eligible sentinel, including the equality case.
        if (length >= stop_at) {
            result.maximum = std::numeric_limits<std::int64_t>::max();
            result.mates.fill(result.maximum);
            return result;
        }
        if (std::int64_t(end[mate] - begin[mate]) < stop_at) return complete(end[mate] - begin[mate]);
        const auto start = seed.read_start.value, finish = start + seed.length;
        const auto genome_start = seed.genome_start.value, genome_end = genome_start + seed.length;
        const auto left_length = std::min(start - begin[mate], genome_start);
        const auto right_length = std::min(end[mate] - finish, genome.size() - genome_end);
        const auto before = extensionPeakBelow<-1>(sequence, genome, start - 1, genome_start - 1,
            left_length, stop_at - length - std::int64_t(right_length));
        const auto left_upper = length + before + std::int64_t(right_length);
        if (left_upper < stop_at) return complete(left_upper);
        // The left flank is exact here: a conservative early return would have
        // made left_upper strictly smaller than stop_at.
        const auto after = extensionPeakBelow<1>(sequence, genome, finish, genome_end,
            right_length, stop_at - length - before);
        const auto upper = length + before + after;
        if (upper < stop_at) return complete(upper);
        result.maximum = std::numeric_limits<std::int64_t>::max();
        result.mates.fill(result.maximum);
        return result;
    }
    constexpr auto lowest = std::numeric_limits<std::int64_t>::min() / 4;
    std::array<std::int64_t, 2> left{lowest, lowest}, right{lowest, lowest};
    for (const auto& seed : window.seeds) {
        const auto mate = static_cast<unsigned>(seed.mate);
        ++counts[mate];
        left[mate] = std::max(left[mate], -std::int64_t(seed.read_start.value));
        right[mate] = std::max(right[mate], std::int64_t(seed.read_start.value + seed.length));
    }
    const auto reward = [&](std::uint64_t seeds) -> std::int64_t {
        return seeds ? std::min<std::uint64_t>(seeds - 1, block_capacity - 1) *
            std::int64_t(positive_sj_bonus) : 0;
    };
    std::array<std::int64_t, 2> bonus{reward(counts[0]), reward(counts[1])};
    auto joint_bonus = reward(window.seeds.size());
#ifndef KRINON_KEEP_MATE_GAP_BONUS
    // One of the min(n, block_capacity) - 1 boundaries must change mates.
    // The cap applies before subtracting it. Single-mate paths keep their bound.
    if (counts[0] && counts[1]) joint_bonus -= positive_sj_bonus;
#endif
    WindowScoreBound result;
    const auto update = [&] {
        std::array<std::int64_t, 2> span{};
        for (unsigned mate = 0; mate < 2; ++mate) {
            if (!counts[mate]) continue;
            span[mate] = left[mate] + right[mate];
            result.mates[mate] = span[mate] + bonus[mate];
        }
        result.maximum = std::max(result.mates[0], result.mates[1]);
        if (counts[0] && counts[1])
            result.maximum = std::max(result.maximum, span[0] + span[1] + joint_bonus);
        if (result.maximum < stop_at) return false;
        if constexpr (check_starts) {
            // Consult the index only when the bonus alone keeps the window
            // alive. A possible start ends this scan immediately. Otherwise
            // continue with the same endpoints and no bonus, without repeating
            // earlier extensions. Any earlier cutoff was more permissive.
            if (filter && joint_bonus > 0 && span[0] + span[1] < stop_at &&
                !possiblePairedStart(*filter, read, window, begin, end)) {
                bonus = {};
                joint_bonus = 0;
                result.mates = span;
                result.maximum = span[0] + span[1];
                return false;
            }
        }
        result.maximum = std::numeric_limits<std::int64_t>::max();
        result.mates.fill(result.maximum);
        return true;
    };
    const unsigned mate = counts[0] ? 0 : 1;
    const bool one_mate = (read.mates.size() == 1 || mate_scores) && window.seeds.size() > 1 &&
        counts[mate] == window.seeds.size() && stop_at != std::numeric_limits<std::int64_t>::max();
    if (one_mate) stop_at = one_mate_limit(mate);
    // Zero-length extension is always available. If seed endpoints alone make
    // the bound too high to prune, no reference bases need to be read.
    if (update()) return result;
    if (one_mate) {
        const auto maximum = std::int64_t(end[mate] - begin[mate]) + bonus[mate];
        if (maximum < stop_at) {
            result.maximum = result.mates[mate] = maximum;
            return result;
        }
        const auto left_cutoff = stop_at - std::int64_t(end[mate]) - bonus[mate];
        for (const auto& seed : window.seeds) {
            if (left[mate] == -std::int64_t(begin[mate])) break;
            const auto start = seed.read_start.value, genome_start = seed.genome_start.value;
            const auto before = extensionPeakBelow<-1>(sequence, genome, start - 1, genome_start - 1,
                std::min(start - begin[mate], genome_start), std::max(left_cutoff, left[mate]) + std::int64_t(start));
            left[mate] = std::max(left[mate], before - std::int64_t(start));
            // Reaching the cutoff has an exact witness; a conservative helper
            // result stays below it and cannot displace an exact winner.
            if (update()) return result;
        }
        // Every left flank has been considered. The unvisited right maximum
        // is bounded by the mate end, not by the initial seed endpoints.
        const auto upper = left[mate] + std::int64_t(end[mate]) + bonus[mate];
        if (upper < stop_at) {
            result.maximum = result.mates[mate] = upper;
            return result;
        }
        // The left maximum is exact here. Apply the same cutoff invariant to
        // the right endpoints; subtraction order avoids a large intermediate.
        const auto right_cutoff = stop_at - bonus[mate] - left[mate];
        for (const auto& seed : window.seeds) {
            if (right[mate] == std::int64_t(end[mate])) break;
            const auto finish = seed.read_start.value + seed.length;
            const auto genome_end = seed.genome_start.value + seed.length;
            const auto after = extensionPeakBelow<1>(sequence, genome, finish, genome_end,
                std::min(end[mate] - finish, genome.size() - genome_end),
                std::max(right_cutoff, right[mate]) - std::int64_t(finish));
            right[mate] = std::max(right[mate], std::int64_t(finish) + after);
            if (update()) return result;
        }
        return result;
    }
    for (const auto& seed : window.seeds) {
        const auto mate = static_cast<unsigned>(seed.mate);
        const auto start = seed.read_start.value, finish = start + seed.length;
        const auto genome_start = seed.genome_start.value, genome_end = genome_start + seed.length;
        if (left[mate] < -std::int64_t(begin[mate])) {
            const auto before = extensionPeak<-1>(sequence, genome, start - 1, genome_start - 1,
                std::min(start - begin[mate], genome_start), std::int64_t(start) + left[mate]);
            left[mate] = std::max(left[mate], std::int64_t(before) - std::int64_t(start));
        }
        if (right[mate] < std::int64_t(end[mate])) {
            const auto after = extensionPeak<1>(sequence, genome, finish, genome_end,
                std::min(end[mate] - finish, genome.size() - genome_end), right[mate] - std::int64_t(finish));
            right[mate] = std::max(right[mate], std::int64_t(finish) + after);
        }
        if (update()) return result;
    }
    return result;
}

WindowScoreBound windowScoreBound(const GenomeReferenceData& reference, const MappingRead& read,
    const AlignmentWindow& window, Score bonus, std::int64_t stop_at,
    const std::array<Score, 2>* mate_scores) {
    return scoreBound<false>(reference, read, window, bonus, stop_at, mate_scores, nullptr);
}

WindowScoreBound pairedWindowScoreBound(const GenomeReferenceData& reference, const MappingRead& read,
    const AlignmentWindow& window, Score bonus, std::int64_t stop_at,
    const std::array<Score, 2>* mate_scores, const JunctionFilter* filter) {
#ifdef KRINON_KEEP_PAIRED_START_BONUS
    return windowScoreBound(reference, read, window, bonus, stop_at, mate_scores);
#else
    return scoreBound<true>(reference, read, window, bonus, stop_at, mate_scores, filter);
#endif
}

} // namespace krinon::star2711b::krinon_stitch
