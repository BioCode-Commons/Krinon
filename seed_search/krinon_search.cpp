#include "krinon_search.hpp"
#include "interleaved_test_events.hpp"
#include "krinon_packed_search.hpp"

#include <algorithm>
#include <cstring>
#include <cerrno>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif
#include <utility>

namespace krinon::star2711b {

KrinonSeedSearch::KrinonSeedSearch(std::shared_ptr<const SuffixArrayIndex> index,
    std::shared_ptr<const GenomeReferenceData> reference,
    std::shared_ptr<const KrinonSearchExtension> extension, SeedConfig config)
    : index_(std::move(index)), reference_(std::move(reference)),
      extension_(std::move(extension)), config_(config),
      genome_(std::make_unique_for_overwrite<std::uint8_t[]>(index_->physicalLength())),
      lcp_(extension_->lcp().data()) {
    const auto* setting=std::getenv("KRINON_INDEX_ANON_HUGE");
    const bool huge=setting && std::strcmp(setting,"1")==0;
    const auto begin=reinterpret_cast<std::uintptr_t>(genome_.get());
    const auto bytes=index_->physicalLength();
    std::uintptr_t page=0;
    std::pair<std::size_t,std::size_t> advice{};
    const char* outcome="unsupported";
    const char* reason="platform";
    int saved_errno=0;
    long pid=0;
    if (huge) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
        pid=static_cast<long>(::getpid());
        const auto size=::sysconf(_SC_PAGESIZE);
        if (size<=0) { outcome="skipped"; reason="page_size"; }
        else {
            page=static_cast<std::uintptr_t>(size);
            advice=detail::genomeAdviceRange(begin,bytes,page);
            if (advice.second==0) { outcome="skipped"; reason="no_complete_pages"; }
            else if (::madvise(genome_.get()+advice.first,advice.second,MADV_HUGEPAGE)==0) {
                outcome="advised"; reason="none";
            } else { saved_errno=errno; outcome="fallback"; reason="madvise"; }
        }
#endif
    }
    const auto record=[&](const char* phase) {
        if (huge) std::fprintf(stderr,
            "seed_genome_advice phase=%s pid=%ld buffer_begin=%" PRIuPTR
            " buffer_bytes=%" PRIu64 " page_bytes=%" PRIuPTR
            " advice_begin=%" PRIuPTR " advice_bytes=%zu outcome=%s reason=%s errno=%d\n",
            phase,pid,begin,bytes,page,begin+advice.first,advice.second,
            outcome,reason,saved_errno);
    };
    record("before_init");
    // Match the core SA's physical coordinates once, before workers start.
    // Each forward/reverse segment ends with the existing 20-base separator.
    auto* destination = genome_.get();
    for (const auto bases : {reference_->storage().forward, reference_->synthetic()}) {
        std::memcpy(destination, bases.data(), bases.size());
        destination += bases.size();
        std::fill_n(destination, 20, static_cast<std::uint8_t>(BaseCode::GenomePadding));
        destination += 20;
        for (std::size_t offset = 0; offset < bases.size(); ++offset) {
            const auto base = static_cast<std::uint8_t>(bases[bases.size() - 1 - offset]);
            destination[offset] = base < 4 ? base ^ 3 : base;
        }
        destination += bases.size();
        std::fill_n(destination, 20, static_cast<std::uint8_t>(BaseCode::GenomePadding));
        destination += 20;
    }
    record("ready");
}

KrinonSeedSearch::Match KrinonSeedSearch::longest(std::span<const BaseCode> query) const {
    const auto& suffixes = index_->suffixArray();

    const auto k = extension_->config().kmer_bases;
    SuffixInterval domain{0, suffixes.size()};
    auto search = domain;
    std::uint64_t known = 0;
    const auto length = static_cast<unsigned>(std::min<std::size_t>(query.size(), k));
    std::uint64_t bucket_code = 0;
    for (unsigned i = 0; i < length; ++i)
        bucket_code = (bucket_code << 2) | static_cast<unsigned>(query[i]);
    bucket_code <<= 2 * (k - length);
    const auto directory = extension_->entry(bucket_code);
    if (length < k || directory.count == 0) {
        const auto matched = std::min(length, directory.prefix);
        if (matched == 0) return {};
        const auto shift = 2 * (k - matched);
        const auto first = (bucket_code >> shift) << shift;
        const auto last = first | ((1ULL << shift) - 1);
        const auto left = extension_->entry(first);
        const auto right = extension_->entry(last);
        const auto begin = left.begin;
        auto end = right.begin + std::max<std::uint64_t>(right.count, 1);
        if (end - begin > config_.seedMultimapNmax)
            return {matched, {begin, end}};
        while (end < suffixes.size() && lcp_[end] >= matched) {
            ++end;
            if (end - begin > config_.seedMultimapNmax)
                return {matched, {begin, end}};
        }
        return {matched, {begin, end}};
    } else {
        const SuffixInterval bucket{directory.begin, directory.begin + directory.count};
        // A nonempty bucket is the complete interval for this canonical k-mer.
        domain = search = bucket;
        known = k;
        if (query.size() == k) return {k, bucket};
        if (bucket.end - bucket.begin == 1) {
            const auto* text = genome_.get() + suffixes[bucket.begin];
            auto matched = known;
            while (matched < query.size() && text[matched] == static_cast<std::uint8_t>(query[matched]))
                ++matched;
            return {matched, bucket};
        }
        const auto samples = extension_->config().samples_per_bucket;
        const auto count = bucket.end - bucket.begin;
        if (count > samples) {
            const auto sampled = extension_->sampleBucket(bucket_code);
            const auto length = std::min<std::size_t>(16, query.size() - k);
            std::uint64_t tail = 0;
            for (unsigned i = 0; i < length; ++i) tail = (tail << 2) | static_cast<unsigned>(query[k + i]);
            const auto shift = 2 * (16 - length);
            const auto low_code = tail << shift;
            const auto high_code = low_code | ((1ULL << shift) - 1);
            unsigned left = 0, right = samples;
            while (right - left > 1) {
                const auto middle = left + (right - left) / 2;
                const auto value = sampled[middle];
                if (value < low_code) left = middle;
                else if (value > high_code) right = middle;
                else {
                    if (length == 16) {
                        left = right = middle;
                        while (left && sampled[left] == low_code) --left;
                        while (right < samples && sampled[right] == high_code) ++right;
                        break;
                    }
                    auto bound = middle;
                    while (bound - left > 1) {
                        const auto probe = left + (bound - left) / 2;
                        const auto value = sampled[probe];
                        if (value < low_code) left = probe;
                        else if (value > low_code) bound = probe;
                        else {
                            left = probe;
                            while (left && sampled[left] == low_code) --left;
                            break;
                        }
                    }
                    bound = middle;
                    while (right - bound > 1) {
                        const auto probe = bound + (right - bound) / 2;
                        const auto value = sampled[probe];
                        if (value < high_code) bound = probe;
                        else if (value > high_code) right = probe;
                        else {
                            right = probe;
                            while (right < samples && sampled[right] == high_code) ++right;
                            break;
                        }
                    }
                    break;
                }
            }
            search.begin = bucket.begin + left * count / samples;
            // Include the right sampled suffix: for an absent tail it can
            // be the only suffix attaining the longest partial match.
            search.end = right == samples ? bucket.end :
                bucket.begin + right * count / samples + 1;

        }
    }

    // Keep both bracket endpoints, then resolve the two adjacent suffixes.
    auto lower = search.begin, upper = search.end - 1;
    auto lower_equal = known, upper_equal = known;
    std::uint64_t best_rank = lower;
    std::uint64_t best_length = 0;
    while (upper - lower > 1) {
        const auto middle = lower + (upper - lower) / 2;
        const auto* text = genome_.get() + suffixes[middle];
        auto matched = std::min(lower_equal, upper_equal);
        while (matched < query.size() && text[matched] == static_cast<std::uint8_t>(query[matched]))
            ++matched;
        if (matched == query.size()) {
            best_length = matched;
            best_rank = middle;
            break;
        }
        if (text[matched] < static_cast<std::uint8_t>(query[matched])) {
            lower = middle;
            lower_equal = matched;
        } else {
            upper = middle;
            upper_equal = matched;
        }
    }
    if (best_length == 0) {
        const auto* left = genome_.get() + suffixes[lower];
        while (lower_equal < query.size() && left[lower_equal] == static_cast<std::uint8_t>(query[lower_equal]))
            ++lower_equal;
        if (lower_equal == query.size()) {
            best_length = lower_equal;
            best_rank = lower;
        } else {
            const auto* right = genome_.get() + suffixes[upper];
            while (upper_equal < query.size() && right[upper_equal] == static_cast<std::uint8_t>(query[upper_equal]))
                ++upper_equal;
            best_length = std::max(lower_equal, upper_equal);
            best_rank = lower_equal == best_length ? lower : upper;
        }
    }
    if (best_length == 0) return {};
    if (known && best_length == known) return {best_length, domain};
    auto begin = best_rank, end = best_rank + 1;
    // Seeds are shorter than 255 bases; compare adjacent LCP entries directly.
    // Once over the limit, the interval is only a count lower bound.
    // store() filters it before occurrence delivery.
    while (begin > domain.begin && lcp_[begin] >= best_length) {
        --begin;
        if (end - begin > config_.seedMultimapNmax)
            return {best_length, {begin, end}};
    }
    while (end < domain.end && lcp_[end] >= best_length) {
        ++end;
        if (end - begin > config_.seedMultimapNmax)
            return {best_length, {begin, end}};
    }
    return {best_length, {begin, end}};
}

void KrinonSeedSearch::preparePrefixes(Match match, std::uint64_t length,
    std::uint64_t stride, std::span<SuffixSeedPrefix> prefixes) const {
    KRINON_PREFIX_EVENT(match.length,match.suffixes.begin,match.suffixes.end,length,stride,prefixes.size());
    auto begin = match.suffixes.begin, end = match.suffixes.end;
    for (std::size_t i = 0; i < prefixes.size(); ++i) {
        const auto requested = length - i * stride;
        if (requested > match.length) {
            prefixes[i] = {};
            continue;
        }
        // Shorter prefixes contain this interval. Once over the limit,
        // all remaining prefixes are also filtered without further expansion.
        if (end - begin <= config_.seedMultimapNmax) {
            while (begin && lcp_[begin] >= requested) {
                --begin;
                if (end - begin > config_.seedMultimapNmax) break;
            }
            if (end - begin <= config_.seedMultimapNmax) {
                while (end < index_->suffixArray().size() && lcp_[end] >= requested) {
                    ++end;
                    if (end - begin > config_.seedMultimapNmax) break;
                }
            }
        }
        prefixes[i] = {requested, begin, end};
    }
}

bool KrinonSeedSearch::store(SuffixSeedSearchResult& out, Match match,
    std::uint64_t offset, unsigned direction, MateId mate_id) const {
    KRINON_STORE_EVENT(match.length,match.suffixes.begin,match.suffixes.end,offset,direction,mate_id,out.pieces.size());
    auto& counters = out.counters;
    const auto count = match.suffixes.end - match.suffixes.begin;
    if (count > config_.seedMultimapNmax) {
        if (counters.min_multimaps == 0 || count < counters.min_multimaps) {
            counters.min_multimaps = count;
            counters.min_multimap_length = match.length;
        }
        return true;
    }
    // Count search deliveries, including entries removed by coordinate dedup.
    counters.all_alignments += count;
    (count == 1 ? counters.unique_alignments : counters.multiple_alignments) += count;
    auto position = out.pieces.size();
    while (position) {
        const auto& previous = out.pieces[position - 1];
        if (previous.read_start < offset) break;
        if (previous.read_start == offset && previous.length >= match.length) {
            if (previous.length == match.length) return true;
            break;
        }
        --position;
    }
    if (out.pieces.size() == config_.seedPerReadNmax) return false;
    out.pieces.insert(out.pieces.begin() + position,
        {offset, match.length, direction, count, match.suffixes.begin,
         match.suffixes.end - 1, static_cast<unsigned>(mate_id)});
    if (count == 1) counters.max_unique_length = std::max(counters.max_unique_length, match.length);
    else if (counters.min_multimaps == 0 || count < counters.min_multimaps) {
        counters.min_multimaps = count;
        counters.min_multimap_length = match.length;
    }
    return true;
}

Status KrinonSeedSearch::search(const MappingRead& read, SuffixSeedSearchResult& out) const {
    out.splits.clear();
    out.pieces.clear();
    out.counters = {};
    out.map_marker = 0;
    const auto length = read.budget.legacy_Lread;
    if (length == 0) return std::monostate{};
    auto& counters = out.counters;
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
        do { ++position; } while (position < length && static_cast<unsigned>(read.encoded[0][position]) < 4);
        counters.no_good_piece_length = std::max(counters.no_good_piece_length, position - start);
        if (position - start >= config_.seedSplitMin)
            out.splits.push_back({{ReadOffset{start}, ReadOffset{position}}, static_cast<MateId>(mate)});
    }
    const auto splits = index_->suffixArray().empty() ? std::span<const SplitSegment>{} : std::span<const SplitSegment>(out.splits);
    const auto spacing = std::min(config_.seedSearchStartLmax,
        static_cast<std::uint64_t>(config_.seedSearchStartLmaxOverLread * (length - 1)));
    for (const auto& split : splits) {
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
                                KRINON_LOOKUP_SITE(0); initial_match[source] = KRINON_NATURAL_LOOKUP(std::span(read.encoded[source ? 2 : 0]).subspan(source_origin, size));
                                initial_ready[source] = true;
                            }
                            out.prefixes[source].resize(starts);
                            preparePrefixes(initial_match[source], size, stride, out.prefixes[source]);
                            prefixes_ready[source] = true;
                        }
                        // A completed tail is the opposite query's prefix.
                        // Keep its native SA interval and source direction.
                        const auto& prefix = out.prefixes[source][start];
                        const auto offset = direction ? first : first + initial;
                        if (!store(out, {prefix.length, {prefix.begin, prefix.end}},
                                   offset, source, split.mate))
                            return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                           "seedPerReadNmax exceeded"};
                    } else {
                        while (consumed + config_.seedMapMin < size) {
                            const auto remaining = size - consumed;
                            Match match;
                            if (consumed == 0) {
                                if (!initial_ready[direction]) {
                                    KRINON_LOOKUP_SITE(1); initial_match[direction] = KRINON_NATURAL_LOOKUP(sequence.subspan(origin, size));
                                    initial_ready[direction] = true;
                                }
                                match = initial_match[direction];
                            } else { KRINON_LOOKUP_SITE(3); match = KRINON_NATURAL_LOOKUP(sequence.subspan(origin + consumed, remaining)); }
                            if (match.length == 0)
                                return Failure{ErrorKind::Index, Stage::Seed, read.fragment, 1,
                                               "zero-length seed would not advance"};
                            const auto offset = direction ? first + size - consumed - match.length : first + consumed;
                            if (!store(out, match, offset, direction, split.mate))
                                return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                               "seedPerReadNmax exceeded"};
                            if (direction == 0 && start == 0 && consumed == 0 &&
                                first + match.length == size) omit_reverse_first = true;
                            if (match.length == remaining) covered = remaining;
                            consumed += match.length;
                        }
                    }
                }
                if (config_.seedSearchLmax) {
                    const auto available = direction ? first + size - initial : size - initial;
                    const auto requested = std::min(config_.seedSearchLmax, available);
                    KRINON_LOOKUP_SITE(4); const auto match = KRINON_NATURAL_LOOKUP(sequence.subspan(origin + initial, requested));
                    const auto offset = direction ? first + size - initial - match.length : first + initial;
                    if (!store(out, match, offset, direction, split.mate))
                        return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                       "seedPerReadNmax exceeded"};
                }
            }
        }
    }
    if (length < config_.outFilterMatchNmin) out.map_marker = 999910;
    else if (out.splits.empty()) out.map_marker = 999904;
    else if (counters.all_alignments == 0) out.map_marker = 999901;
    return std::monostate{};
}

Result<std::shared_ptr<const ISeedFinder>> makeKrinonSeedFinder(
    const SearchIndexBundle& bundle, std::shared_ptr<const SeedSearchPlan> plan) {
    auto index = std::static_pointer_cast<const SuffixArrayIndex>(bundle.core);
    auto reference = std::static_pointer_cast<const GenomeReferenceData>(bundle.reference);
    auto extension = std::static_pointer_cast<const KrinonSearchExtension>(
        bundle.findExtension(krinon_search_extension_id));
    const auto* setting = std::getenv("KRINON_SEED_GENOME");
    const std::string_view requested = setting ? setting : "byte";
    if (requested != "byte" && requested != "packed3")
        return Failure{ErrorKind::Config, Stage::Seed, {}, 1,
                       "KRINON_SEED_GENOME must be byte or packed3"};
    std::unique_ptr<ISuffixSeedSearch> search;
    const char* actual = "byte";
    const char* reason = "none";
    if (requested == "packed3") {
        const auto layout = detail::inspectPackedSeedText(reference->storage().forward,
            reference->synthetic(), index->physicalLength());
        if (layout) {
            const auto* pack_setting = std::getenv("KRINON_PACKED_PACKER");
            const std::string_view pack_requested = pack_setting ? pack_setting : "scalar";
            const auto selected = detail::selectPackedPacker(pack_requested, detail::packedPackerHasBmi2());
            if (const auto* failure = std::get_if<Failure>(&selected)) return *failure;
            const auto packer = std::get<detail::PackedPacker>(selected);
            std::fprintf(stderr, "KRINON_PACKED_PACKER requested=%.*s actual=%s\n",
                static_cast<int>(pack_requested.size()), pack_requested.data(), detail::packedPackerName(packer));
            search = std::make_unique<KrinonPackedSeedSearch>(index, reference, extension,
                plan->compatibility_policy, layout, packer);
            actual = "packed3";
        } else reason = layout.reason;
    }
    if (!search) search = std::make_unique<KrinonSeedSearch>(index, reference, extension,
                                                           plan->compatibility_policy);
    std::fprintf(stderr, "KRINON_SEED_GENOME requested=%.*s actual=%s reason=%s\n",
        static_cast<int>(requested.size()), requested.data(), actual, reason);
    auto native_plan = std::make_shared<SeedSearchPlan>(*plan);
    native_plan->delivery.hit_order = HitOrder::BackendNative;
    return makeSuffixSeedFinder(std::move(index), std::move(reference), std::move(native_plan),
                                std::move(search), "krinon-seed-v1");
}

} // namespace krinon::star2711b
