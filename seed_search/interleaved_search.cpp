#include "interleaved_search.hpp"
namespace krinon::star2711b {
InterleavedSearchTask KrinonSeedSearch::searchInterleaved(InterleavedFrame &frame,
                                                          const MappingRead &read,
                                                          SuffixSeedSearchResult &out) const {
    out.splits.clear();
    out.pieces.clear();
    out.counters = {};
    out.map_marker = 0;
    const auto length = read.budget.legacy_Lread;
    if (length == 0)
        co_return std::monostate{};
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
            co_return Failure{ErrorKind::Config, Stage::Seed, read.fragment, 1,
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
                                initial_match[source] = (co_await InterleavedLookup(
                                    *this, std::span(read.encoded[source ? 2 : 0])
                                               .subspan(source_origin, size)));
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
                            co_return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                              "seedPerReadNmax exceeded"};
                    } else {
                        while (consumed + config_.seedMapMin < size) {
                            const auto remaining = size - consumed;
                            Match match;
                            if (consumed == 0) {
                                if (!initial_ready[direction]) {
                                    initial_match[direction] = (co_await InterleavedLookup(
                                        *this, sequence.subspan(origin, size)));
                                    initial_ready[direction] = true;
                                }
                                match = initial_match[direction];
                            } else {
                                match = (co_await InterleavedLookup(
                                    *this, sequence.subspan(origin + consumed, remaining)));
                            }
                            if (match.length == 0)
                                co_return Failure{ErrorKind::Index, Stage::Seed, read.fragment, 1,
                                                  "zero-length seed would not advance"};
                            const auto offset = direction ? first + size - consumed - match.length
                                                          : first + consumed;
                            if (!store(out, match, offset, direction, split.mate))
                                co_return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment,
                                                  1, "seedPerReadNmax exceeded"};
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
                    const auto match = (co_await InterleavedLookup(
                        *this, sequence.subspan(origin + initial, requested)));
                    const auto offset =
                        direction ? first + size - initial - match.length : first + initial;
                    if (!store(out, match, offset, direction, split.mate))
                        co_return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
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
    co_return std::monostate{};
}

} // namespace krinon::star2711b
