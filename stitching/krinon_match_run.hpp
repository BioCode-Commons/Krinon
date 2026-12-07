#pragma once

#include "krinon_state.hpp"
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <string_view>

namespace krinon::star2711b::krinon_stitch::match_run {

enum class Mode { Scalar, Word };
Result<Mode> resolveMode(std::string_view);
Status initialize();
// Written once by SE factory initialization, before workers are published.
// Subsequent factories only observe the same immutable selection.
extern bool word_enabled;
inline bool enabled() noexcept { return word_enabled; }

inline bool range(std::size_t size, std::uint64_t start, std::uint64_t length, int step) {
    if (!length) return true;
    if (start >= size) return false;
    return step == 1 ? length <= size - start : length - 1 <= start;
}

inline unsigned firstByte(std::uint64_t nonzero, int step) {
    // Callers prove nonzero. Byte order follows traversal, not host bit order.
    if constexpr (std::endian::native == std::endian::little)
        return (step == 1 ? std::countr_zero(nonzero) : std::countl_zero(nonzero)) / 8;
    else
        return (step == 1 ? std::countl_zero(nonzero) : std::countr_zero(nonzero)) / 8;
}

// Inputs cover a complete valid range. No pointer is formed for an empty or
// reverse-underflow range. Genome is inspected before touching query: a padding
// byte may legally terminate a scan before an inaccessible query address.
inline std::uint64_t canonicalRun(std::span<const BaseCode> query, std::span<const BaseCode> genome,
    std::uint64_t q, std::uint64_t g, std::uint64_t length, int step) {
    if constexpr (std::endian::native != std::endian::little && std::endian::native != std::endian::big) return 0;
    if (length < 8) return 0;
    if (static_cast<unsigned>(genome[g]) >= 4 || query[q] != genome[g]) return 0;
    constexpr std::uint64_t mask = 0xfcfcfcfcfcfcfcfcULL;
    std::uint64_t done = 0;
    while (length - done >= 8) {
        const auto displacement = step == 1 ? done : -done;
        const auto gi = g + displacement, qi = q + displacement;
        std::uint64_t gw, qw;
        std::memcpy(&gw, genome.data() + (step == 1 ? gi : gi - 7), 8);
        const auto special = gw & mask;
        if (special) {
            // Do not load query bytes past a genome sentinel. A partial block
            // is small and rare, and scalar loads preserve termination order.
            const auto prefix = firstByte(special, step);
            for (unsigned i = 0; i < prefix; ++i) {
                const auto d = step == 1 ? std::uint64_t(i) : -std::uint64_t(i);
                if (query[qi + d] != genome[gi + d]) return done + i;
            }
            return done + prefix;
        }
        std::memcpy(&qw, query.data() + (step == 1 ? qi : qi - 7), 8);
        const auto diff = (qw ^ gw) | (gw & mask);
        if (diff) return done + firstByte(diff, step);
        done += 8;
    }
    while (done < length) {
        const auto d = step == 1 ? done : -done;
        if (static_cast<unsigned>(genome[g + d]) >= 4 || query[q + d] != genome[g + d]) break;
        ++done;
    }
    return done;
}

inline bool extendEligible(std::span<const BaseCode> query, std::span<const BaseCode> genome,
    const ExtensionKey& key, double fraction) {
    return key.length >= 9 && key.length <= std::uint64_t(std::numeric_limits<int>::max()) &&
        (key.step == 1 || key.step == -1) && std::isfinite(fraction) && fraction >= 0 &&
        key.previous_length <= std::numeric_limits<std::uint64_t>::max() - key.length &&
        key.previous_mismatches <= std::numeric_limits<std::uint64_t>::max() - key.length &&
        range(query.size(), key.read, key.length, key.step) &&
        range(genome.size(), key.genome, key.length, key.step);
}

// Same output contract as TransitionEngine's old scalar miss scanner. An
// ineligible input executes that scalar loop, including int(length) semantics.
inline Extension extendWord(std::span<const BaseCode> sequence, std::span<const BaseCode> genome,
    const ExtensionKey& key, std::uint64_t maximum, double fraction) {
    Extension result;
    Score score = 0;
    std::uint64_t matches = 0, mismatches = 0;
    const bool merge = extendEligible(sequence, genome, key, fraction);
    int traversed = 0;
    for (; traversed < static_cast<int>(key.length); ++traversed) {
        const auto displacement = key.step * traversed;
        const auto g = key.genome + displacement;
        if (g == absent || genome[g] == BaseCode::GenomePadding) {
            if (key.forced) result = {0, 0, maximum + 1, -999999999, true};
            break;
        }
        const auto base = sequence[key.read + displacement];
        if (base == BaseCode::MateSpacer) break;
        if (static_cast<unsigned>(base) > 3 || static_cast<unsigned>(genome[g]) > 3) continue;
        if (base == genome[g]) {
            int run = 1;
            if (merge && key.length - traversed > 8)
                run += static_cast<int>(canonicalRun(sequence, genome,
                    key.read + displacement + key.step, g + key.step,
                    key.length - traversed - 1, key.step));
            matches += run;
            score += run;
            traversed += run - 1;
            // Mismatches stay fixed and eligibility is nondecreasing over an
            // all-match run. Scores strictly increase, so only its endpoint
            // can replace the winner; strict > preserves the original tie.
            if (!key.forced && score > result.score &&
                mismatches + key.previous_mismatches <= std::min(
                    fraction * double(key.previous_length + traversed + 1), double(maximum)))
                result = {std::uint64_t(traversed + 1), matches, mismatches, score, true};
        } else {
            if (!key.forced && mismatches + key.previous_mismatches >= std::min(
                    fraction * double(key.previous_length + key.length), double(maximum))) break;
            ++mismatches;
            --score;
        }
    }
    if (key.forced && !result.performed && traversed > 0)
        result = {std::uint64_t(traversed), matches, mismatches, score, true};
    return result;
}

// The old scalar step and early stop ALWAYS precede merging. During a match
// run score+remaining is constant, so after passing that test no internal
// position can stop before the endpoint. This preserves even conservative
// Below results and ordinary Peak's first-step return at a high threshold.
template<int step, bool below>
inline auto peakWord(std::span<const BaseCode> read, std::span<const BaseCode> genome,
    std::uint64_t read_start, std::uint64_t genome_start, std::uint64_t length,
    std::int64_t minimum_peak) -> std::conditional_t<below, std::int64_t, Score> {
    using Value = std::conditional_t<below, std::int64_t, Score>;
    Value score = 0, best = 0;
    const bool merge = length >= 9 && length <= std::uint64_t(std::numeric_limits<Score>::max()) &&
        range(read.size(), read_start, length, step) && range(genome.size(), genome_start, length, step);
    for (std::uint64_t i = 0; i < length; ++i) {
        const auto base = genome[genome_start + step * i];
        if (base == BaseCode::GenomePadding) break;
        const auto query = read[read_start + step * i];
        if (static_cast<unsigned>(base) < 4 && static_cast<unsigned>(query) < 4) {
            score += base == query ? 1 : -1;
            best = std::max(best, score);
        }
        if constexpr (below) {
            const auto upper = std::max(best, score + std::int64_t(length - i - 1));
            if (upper < minimum_peak) return upper;
            if (upper == best) break;
        } else {
            if (std::int64_t(score) + std::int64_t(length - i - 1) <= std::max<std::int64_t>(best, minimum_peak)) break;
        }
        if (merge && length - i > 8 && static_cast<unsigned>(base) < 4 && base == query) {
            const auto run = canonicalRun(read, genome, read_start + step * (i + 1),
                genome_start + step * (i + 1), length - i - 1, step);
            score += static_cast<Value>(run);
            best = std::max(best, score);
            i += run;
        }
    }
    return best;
}

} // namespace krinon::star2711b::krinon_stitch::match_run
