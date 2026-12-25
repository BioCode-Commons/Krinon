#include "../../selection/star_select.hpp"

#include <array>
#include <iostream>
#include <stdexcept>

using namespace krinon::star2711b;

namespace {
void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void testSelection() {
    MappingRead read{};
    read.budget.legacy_Lread = 100;
    CandidateSet hits{};
    hits.windows.push_back({WindowId{0}, {}});
    // The stitcher's best is the second of two tied hits. Earlier windows
    // can still take priority when an explicit output limit promotes ties.
    const std::array<Score, 5> scores{94, 100, 99, 100, 93};
    for (std::size_t i = 0; i < scores.size(); ++i) {
        auto& hit = hits.candidates.emplace_back();
        hit.id = CandidateId{i};
        hit.metrics.score = scores[i];
        hit.read_start = ReadOffset{5};
        hit.read_length = 80;
        hit.original_read_orientation = Orientation::Reverse;
        hits.windows.front().ordered.push_back(hit.id);
    }
    hits.best = CandidateId{3};
    const auto selector = makeStarAlignmentSelector();
    SelectionConfig config{6, 4, {}, "Old_2.4", "OneBestScore"};
    LegacyRandomState rng{};
    SelectionResult result{};
    const auto select = [&] {
        const auto status = selector->select(read, hits, config, rng, result);
        check(!std::holds_alternative<Failure>(status), "selection failed");
        check(result.candidate_count == 4 && result.best->value == 3, "score threshold or best changed");
    };
    select();
    check(result.ordered.size() == 4 && result.ordered[3].primary && !result.ordered[1].primary,
          "ordinary selection must preserve the stitcher's best");
    check(result.ordered[0].original_read_start.value == 15, "reverse read offset");

    config.outSAMmultNmax = 1;
    select();
    check(result.ordered.size() == 4 && result.ordered[0].candidate.value == 1 &&
          result.ordered[1].candidate.value == 3 && result.ordered[2].candidate.value == 2 &&
          result.ordered[3].candidate.value == 0 && result.ordered[0].primary && !result.ordered[1].primary,
          "promotion must preserve STAR swap order and defer output truncation");

    config.outSAMprimaryFlag = "AllBestScore";
    config.outMultimapperOrder = "Random";
    auto expected = rng;
    select();
    for (unsigned i = 0; i < 4; ++i)
        check(result.ordered[i].primary == (i < 2) &&
              result.ordered[i].primary == (scores[result.ordered[i].candidate.value] == 100),
              "randomization crossed score groups");
    expected.uniform_0_1(expected.engine);
    expected.uniform_0_1(expected.engine);
    check(rng.engine == expected.engine, "unexpected RNG consumption");

    config.outFilterMultimapNmax = 3;
    select();
    check(!result.normalized_coordinates_valid && result.ordered.empty() && rng.engine == expected.engine,
          "excessive hits must stop before normalization and shuffling");
    const auto filtered = filterRead(read, hits, result, {});
    check(std::get<FilterDecision>(filtered).reason == UnmappedReason::TooManyLoci, "excessive hit reason");
}
} // namespace

int main() {
    try {
        testSelection();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
