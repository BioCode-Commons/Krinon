#include "anchor_pair.hpp"
#include "krinon_search.hpp"
#include <limits>
namespace krinon::star2711b {
AnchorPairReason projectContinuousAnchor(const GenomeReferenceData &ref, std::uint64_t p, std::uint64_t P,
                                   std::uint64_t L, AnchorPairHit &h) noexcept {
    const auto R = ref.storage().forward.size();
    if (!P || P >= L || L > 255 || R > (std::numeric_limits<std::uint64_t>::max() - 40) / 2)
        return AnchorPairReason::Projection;
    if (projectFullUnique(ref, p, P, h.prefix) != FullUniqueReason::Eligible ||
        projectFullUnique(ref, p, L, h.full) != FullUniqueReason::Eligible ||
        h.prefix.chromosome.value != h.full.chromosome.value ||
        h.prefix.orientation != h.full.orientation)
        return AnchorPairReason::Projection;
    const auto offset = h.full.orientation == Orientation::Reverse ? L - P : 0;
    if (h.prefix.genome_start.value != h.full.genome_start.value + offset)
        return AnchorPairReason::Projection;
    return AnchorPairReason::Accepted;
}
bool anchorPairProjection(const GenomeReferenceData &ref, const AnchorPairHit &h, std::uint64_t r,
                          std::uint64_t Q) noexcept {
    const auto R = ref.storage().forward.size(), L = h.full.length, p = h.full.physical;
    if (!Q || Q >= L || R > (std::numeric_limits<std::uint64_t>::max() - 40) / 2)
        return false;
    const auto end = 2 * R + 20;
    if (L > end || p > end - L || r != end - L - p)
        return false;
    FullUniqueHit whole, part;
    if (projectFullUnique(ref, r, L, whole) != FullUniqueReason::Eligible ||
        projectFullUnique(ref, r, Q, part) != FullUniqueReason::Eligible)
        return false;
    if (whole.chromosome.value != h.full.chromosome.value ||
        whole.genome_start.value != h.full.genome_start.value ||
        whole.orientation == h.full.orientation)
        return false;
    const auto offset = whole.orientation == Orientation::Reverse ? L - Q : 0;
    return part.chromosome.value == whole.chromosome.value &&
           part.orientation == whole.orientation &&
           part.genome_start.value == whole.genome_start.value + offset;
}
Status KrinonSeedSearch::searchAnchorPair(const MappingRead &read, SuffixSeedSearchResult &out,
                                          AnchorPairProbe &state) const {
    auto &probe = state.whole;
    probe.hit.reset();
    state.accepted = false;
    state.hit.reset();
    state.reason = AnchorPairReason::ReadGuard;
    probe.reason = fullUniqueReadGuard(read, config_);
    if (probe.reason != FullUniqueReason::NoQuery)
        return search(read, out);
    state.reason = AnchorPairReason::NoQuery;
    std::uint64_t last_mismatch = 0, suffix_length = 0;
    out.splits.clear();
    out.pieces.clear();
    out.counters = {};
    out.map_marker = 0;
    const auto length = read.budget.legacy_Lread;
    if (length == 0)
        return std::monostate{};
    auto &counters = out.counters;
    unsigned mate = 0;
    std::uint64_t position = 0;
    while (position < length && out.splits.size() < config_.maxNsplit) {
        const auto base = read.encoded[0][position];
        if (static_cast<unsigned>(base) > 3) {
            mate += base == BaseCode::MateSpacer;
            ++position;
            continue;
        }
        const auto start = position;
        do {
            ++position;
        } while (position < length && static_cast<unsigned>(read.encoded[0][position]) < 4);
        counters.no_good_piece_length = std::max(counters.no_good_piece_length, position - start);
        if (position - start >= config_.seedSplitMin)
            out.splits.push_back(
                {{ReadOffset{start}, ReadOffset{position}}, static_cast<MateId>(mate)});
    }
    const auto splits = index_->suffixArray().empty() ? std::span<const SplitSegment>{}
                                                      : std::span<const SplitSegment>(out.splits);
    const auto spacing =
        std::min(config_.seedSearchStartLmax,
                 static_cast<std::uint64_t>(config_.seedSearchStartLmaxOverLread * (length - 1)));
    for (const auto &split : splits) {
        const auto first = split.read.begin.value;
        const auto size = split.read.end.value - first;
        if (config_.seedSearchStartLmax && spacing == 0)
            return Failure{ErrorKind::Config, Stage::Seed, read.fragment, 1,
                           "seed start step is zero"};
        const auto starts = config_.seedSearchStartLmax && spacing < size ? size / spacing + 1 : 1;
        const auto stride = size / starts;
        bool omit_reverse_first = false;
        Match initial_match[2]{};
        bool initial_ready[2]{}, prefixes_ready[2]{};
        for (unsigned direction = 0; direction != 2; ++direction) {
            const auto origin = direction ? length - first - size : first;
            const auto sequence = std::span(read.encoded[direction ? 2 : 0]);
            std::uint64_t covered = 0;
            for (std::uint64_t start = 0; start < starts; ++start) {
                const auto initial = start * stride;
                auto consumed = initial;
                if (!(direction && start == 0 && omit_reverse_first)) {
                    if (covered >= size - initial && config_.seedMapMin < size - initial) {
                        const auto source = direction ^ 1;
                        if (!prefixes_ready[source]) {
                            if (!initial_ready[source]) {
                                const auto source_origin = source ? length - first - size : first;
                                initial_match[source] =
                                    longest(std::span(read.encoded[source ? 2 : 0])
                                                .subspan(source_origin, size));
                                initial_ready[source] = true;
                            }
                            out.prefixes[source].resize(starts);
                            preparePrefixes(initial_match[source], size, stride,
                                            out.prefixes[source]);
                            prefixes_ready[source] = true;
                        }
                        // A completed tail is the opposite query's prefix.
                        // Keep its native SA interval and source direction.
                        const auto &prefix = out.prefixes[source][start];
                        const auto offset = direction ? first : first + initial;
                        if (!store(out, {prefix.length, {prefix.begin, prefix.end}}, offset, source,
                                   split.mate))
                            return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                           "seedPerReadNmax exceeded"};
                    } else {
                        while (consumed + config_.seedMapMin < size) {
                            const auto remaining = size - consumed;
                            Match match;
                            if (consumed == 0) {
                                if (!initial_ready[direction]) {
                                    initial_match[direction] =
                                        longest(sequence.subspan(origin, size));
                                    initial_ready[direction] = true;
                                }
                                match = initial_match[direction];
                                if (direction == 0 && start == 0 && first == 0 && consumed == 0) {
                                    if (out.splits.size() != 1 || size != length)
                                        probe.reason = FullUniqueReason::Split;
                                    else if (match.length != length)
                                        probe.reason = FullUniqueReason::Partial;
                                    else if (match.suffixes.end - match.suffixes.begin != 1)
                                        probe.reason = FullUniqueReason::Multiple;
                                    else {
                                        FullUniqueHit hit;
                                        hit.rank = match.suffixes.begin;
                                        probe.reason = projectFullUnique(
                                            *reference_, index_->suffixArray()[hit.rank], length,
                                            hit);
                                        if (probe.reason == FullUniqueReason::Eligible)
                                            probe.hit = hit;
                                    }
                                    if (probe.hit) {
                                        state.reason = AnchorPairReason::Whole;
                                        return std::monostate{};
                                    }
                                    // One synchronous attempt while initial_match[0] is alive and
                                    // before store. Decline continues this exact loop and interval.
                                    if (out.splits.size() != 1 || size != length)
                                        state.reason = AnchorPairReason::Split;
                                    else if (match.length == length)
                                        state.reason = AnchorPairReason::Whole;
                                    else if (match.suffixes.end - match.suffixes.begin != 1)
                                        state.reason = AnchorPairReason::Multiple;
                                    else if (match.length < 32 || 2 * match.length < length)
                                        state.reason = AnchorPairReason::Short;
                                    else {
                                        AnchorPairHit hit;
                                        hit.prefix.rank = hit.full.rank = match.suffixes.begin;
                                        state.reason = projectContinuousAnchor(
                                            *reference_, index_->suffixArray()[hit.prefix.rank],
                                            match.length, length, hit);
                                        if (state.reason == AnchorPairReason::Accepted) {
                                            for (std::uint64_t q = match.length; q < length; ++q) {
                                                const auto base = genome_[hit.full.physical + q];
                                                if (base > 3) {
                                                    state.reason = AnchorPairReason::Noncanonical;
                                                    break;
                                                }
                                                if (base != static_cast<unsigned>(sequence[q])) {
                                                    ++hit.mismatches;
                                                    last_mismatch = q;
                                                }
                                                if (hit.mismatches > 2) {
                                                    state.reason =
                                                        AnchorPairReason::TooManyMismatch;
                                                    break;
                                                }
                                                if (hit.mismatches > read.budget.mismatch_limit) {
                                                    state.reason = AnchorPairReason::MismatchBudget;
                                                    break;
                                                }
                                            }
                                            state.hit = hit;
                                            if (state.reason == AnchorPairReason::Accepted &&
                                                hit.mismatches == 0)
                                                return Failure{ErrorKind::Internal, Stage::Seed,
                                                               read.fragment, 1,
                                                               "partial singleton has zero "
                                                               "mismatches at its full locus"};
                                        }
                                    }
                                    if (state.reason == AnchorPairReason::Accepted) {
                                        suffix_length = length - 1 - last_mismatch;
                                        if (suffix_length < 14)
                                            state.reason = AnchorPairReason::PairShort;
                                        if (state.reason == AnchorPairReason::Accepted) {
                                            // Original full natural direction1 query: no store,
                                            // prefix or coverage mutation.
                                            initial_match[1] = longest(
                                                std::span(read.encoded[2]).subspan(0, length));
                                            initial_ready[1] = true;
                                            const auto &reverse = initial_match[1];
                                            if (reverse.length != suffix_length ||
                                                reverse.suffixes.end - reverse.suffixes.begin != 1)
                                                state.reason = AnchorPairReason::PairMatch;
                                            else {
                                                const auto reverse_physical =
                                                    index_->suffixArray()[reverse.suffixes.begin];
                                                if (!anchorPairProjection(*reference_, *state.hit,
                                                                          reverse_physical,
                                                                          suffix_length))
                                                    state.reason = AnchorPairReason::PairProjection;
                                            }
                                        }
                                    }
                                    if (state.reason == AnchorPairReason::Accepted) {
                                        if (!state.callback)
                                            return Failure{ErrorKind::Internal, Stage::Seed,
                                                           read.fragment, 1,
                                                           "anchor callback missing"};
                                        auto decision = state.callback(state.context, *state.hit);
                                        if (auto *failure = std::get_if<Failure>(&decision)) {
                                            if (!failure->fragment)
                                                failure->fragment = read.fragment;
                                            return *failure;
                                        }
                                        state.accepted = std::get<AnchorPairDecision>(decision) ==
                                                         AnchorPairDecision::Accept;
                                        if (!state.accepted)
                                            state.reason = AnchorPairReason::Postcondition;
                                        if (state.accepted)
                                            return std::monostate{};
                                    }
                                }
                            } else
                                match = longest(sequence.subspan(origin + consumed, remaining));
                            if (match.length == 0)
                                return Failure{ErrorKind::Index, Stage::Seed, read.fragment, 1,
                                               "zero-length seed would not advance"};
                            const auto offset = direction ? first + size - consumed - match.length
                                                          : first + consumed;
                            if (!store(out, match, offset, direction, split.mate))
                                return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                               "seedPerReadNmax exceeded"};
                            if (direction == 0 && start == 0 && consumed == 0 &&
                                first + match.length == size)
                                omit_reverse_first = true;
                            if (match.length == remaining)
                                covered = remaining;
                            consumed += match.length;
                        }
                    }
                }
                if (config_.seedSearchLmax) {
                    const auto available = direction ? first + size - initial : size - initial;
                    const auto requested = std::min(config_.seedSearchLmax, available);
                    const auto match = longest(sequence.subspan(origin + initial, requested));
                    const auto offset =
                        direction ? first + size - initial - match.length : first + initial;
                    if (!store(out, match, offset, direction, split.mate))
                        return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                       "seedPerReadNmax exceeded"};
                }
            }
        }
    }
    if (length < config_.outFilterMatchNmin)
        out.map_marker = 999910;
    else if (out.splits.empty())
        out.map_marker = 999904;
    else if (counters.all_alignments == 0)
        out.map_marker = 999901;
    return std::monostate{};
}

} // namespace krinon::star2711b
