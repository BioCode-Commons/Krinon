#include "krinon_state.hpp"

#include <algorithm>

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

} // namespace

bool scoreBoundApplicable(const ScoreConfig& score) {
    return score.scoreGap <= 0 && score.scoreGapNoncan <= 0 && score.scoreGapGCAG <= 0 &&
        score.scoreGapATAC <= 0 && score.scoreDelOpen <= 0 && score.scoreDelBase <= 0 &&
        score.scoreInsOpen <= 0 && score.scoreInsBase <= 0 && score.scoreGenomicLengthLog2scale <= 0;
}

WindowScoreBound windowScoreBound(const GenomeReferenceData& reference, const MappingRead& read,
    const AlignmentWindow& window, Score positive_sj_bonus, std::int64_t stop_at) {
    const auto reverse = static_cast<unsigned>(window.orientation) ^ read.revert_strand;
    const auto& sequence = read.encoded[reverse ? 2 : 0];
    const auto genome = reference.starGenome();
    std::array<std::uint64_t, 2> begin{}, end{}, counts{};
    for (unsigned mate = 0; mate < read.mates.size(); ++mate) {
        const auto range = read.mates[mate].combined_forward_interval;
        begin[mate] = reverse ? read.budget.legacy_Lread - range.end.value : range.begin.value;
        end[mate] = reverse ? read.budget.legacy_Lread - range.begin.value : range.end.value;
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
    const std::array<std::int64_t, 2> bonus{reward(counts[0]), reward(counts[1])};
    const auto joint_bonus = reward(window.seeds.size());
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
        result.maximum = std::numeric_limits<std::int64_t>::max();
        result.mates.fill(result.maximum);
        return true;
    };
    // Zero-length extension is always available. If seed endpoints alone make
    // the bound too high to prune, no reference bases need to be read.
    if (update()) return result;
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

} // namespace krinon::star2711b::krinon_stitch
