#include "full_unique.hpp"
#include "krinon_search.hpp"
#include <algorithm>
namespace krinon::star2711b {
const char *fullUniqueReasonName(FullUniqueReason r) noexcept {
    constexpr const char *names[] = {"unsupported", "read_shape", "length",   "split",
                                     "no_query",    "partial",    "multiple", "gap",
                                     "synthetic",   "chromosome", "eligible"};
    return static_cast<unsigned>(r) < static_cast<unsigned>(FullUniqueReason::Count)
               ? names[static_cast<unsigned>(r)]
               : "invalid";
}
FullUniqueReason fullUniqueReadGuard(const MappingRead &r, const SeedConfig &c) noexcept {
    const auto L = r.budget.legacy_Lread;
    if (c.seedSearchLmax || !c.seedMultimapNmax)
        return FullUniqueReason::Unsupported;
    if (!L || L > 255 || L < c.seedSplitMin || L <= c.seedMapMin || L < c.outFilterMatchNmin)
        return FullUniqueReason::Length;
    if (r.mates.size() != 1 || r.revert_strand || r.budget.legacy_original_pair_length != L ||
        r.budget.biological_bases != L || r.budget.mismatch_limit > L)
        return FullUniqueReason::ReadShape;
    const auto &m = r.mates[0];
    const auto &x = m.clipping;
    if (m.original_length != L || m.clipped_length != L || m.reverse_complemented_in_combined ||
        m.combined_forward_interval.begin.value || m.combined_forward_interval.end.value != L ||
        x.fixed_5p || x.fixed_3p || x.adapter_5p || x.adapter_3p || x.after_adapter_5p ||
        x.after_adapter_3p || x.total_5p || x.total_3p)
        return FullUniqueReason::ReadShape;
    for (const auto &s : r.encoded)
        if (s.size() != L)
            return FullUniqueReason::ReadShape;
    return FullUniqueReason::NoQuery;
}
FullUniqueReason projectFullUnique(const GenomeReferenceData &ref, std::uint64_t p, std::uint64_t L,
                                   FullUniqueHit &hit) noexcept {
    const auto R = ref.storage().forward.size();
    std::uint64_t g;
    Orientation strand;
    if (p < R && L <= R - p) {
        g = p;
        strand = Orientation::Forward;
    } else if (p >= R + 20 && p < 2 * R + 20 && L <= 2 * R + 20 - p) {
        g = 2 * R + 20 - L - p;
        strand = Orientation::Reverse;
    } else
        return p >= 2 * R + 40 ? FullUniqueReason::Synthetic : FullUniqueReason::Gap;
    const auto &chromosomes = ref.storage().metadata.chromosomes;
    auto at = std::upper_bound(chromosomes.begin(), chromosomes.end(), g,
                               [](auto g, const auto &c) { return g < c.start.value; });
    if (at == chromosomes.begin())
        return FullUniqueReason::Chromosome;
    --at;
    if (g < at->start.value || g - at->start.value > at->length ||
        L > at->length - (g - at->start.value))
        return FullUniqueReason::Chromosome;
    hit.physical = p;
    hit.length = L;
    hit.genome_start = GenomeOffset{g};
    hit.orientation = strand;
    hit.chromosome = at->id;
    return FullUniqueReason::Eligible;
}
Status KrinonSeedSearch::searchFullUnique(const MappingRead &read, SuffixSeedSearchResult &out,
                                          FullUniqueProbe &probe) const {
    probe.hit.reset();
    probe.reason = fullUniqueReadGuard(read, config_);
    if (probe.reason != FullUniqueReason::NoQuery)
        return search(read, out);
    // This is the original natural query loop. Rejecting a certificate keeps
    // its query result and continues the original store/prefix order.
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
                                    if (probe.hit)
                                        return std::monostate{};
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
