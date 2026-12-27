#include "krinon_search.hpp"
#include "shared_seed_compare.hpp"
#include "lane_bounds.hpp"
#include "layer_bounds.hpp"
#include "sampled_bound.hpp"

#include <algorithm>
#include <bit>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <string_view>
#include <utility>

namespace krinon::star2711b {

namespace {

struct SampleBounds {
    unsigned below, through;
};

inline SampleBounds sampleBounds(const KrinonShortSamples& row, unsigned low, unsigned high) {
    const auto& keys = row.keys;
    unsigned below = 0, through = 0;
    for (const auto key : keys) {
        below += key < low;
        through += key <= high;
    }
    return {below, through};
}

// Define KRINON_LEGACY_SEED_SEARCH to use the original traversal and probes.
#ifdef KRINON_LEGACY_SEED_SEARCH
constexpr bool reuseSeeds = false;
#else
constexpr bool reuseSeeds = true;
#endif

// A split and direction fix the entire query from any given position.
// Each start visits strictly increasing positions. A second visit therefore
// belongs to a later start, after finish() has recorded the first walk.
class CompletedTails {
public:
    static constexpr unsigned maxLength = 256;
private:
    struct Tail {
        std::uint64_t unique, multiple, covered;
    };
    // Bound stack use even when the read has many very short matches.
    // Unrecorded positions simply take the usual search path.
    Tail tails_[32];
    std::uint8_t slots_[maxLength]{};
    unsigned count_ = 0;
public:
    unsigned size() const noexcept { return count_; }

    bool visit(std::uint64_t position, SuffixSeedCounters& counters,
               std::uint64_t& completed) noexcept {
        if (const auto slot = slots_[position]) {
            // store() counted duplicates before removing them. The pieces
            // and extrema already include all these matches, even if some
            // were filtered. Only the additive counters must be repeated.
            const auto& tail = tails_[slot - 1];
            counters.unique_alignments += tail.unique;
            counters.multiple_alignments += tail.multiple;
            counters.all_alignments += tail.unique + tail.multiple;
            completed = tail.covered;
            return true;
        }
        if (count_ < std::size(tails_)) {
            tails_[count_] = {counters.unique_alignments, counters.multiple_alignments, 0};
            slots_[position] = static_cast<std::uint8_t>(++count_);
        }
        return false;
    }

    void finish(unsigned first, const SuffixSeedCounters& counters,
                std::uint64_t completed) noexcept {
        for (; first < count_; ++first) {
            auto& tail = tails_[first];
            tail.unique = counters.unique_alignments - tail.unique;
            tail.multiple = counters.multiple_alignments - tail.multiple;
            tail.covered = completed;
        }
    }
};

inline std::uint64_t extendMatch(std::span<const BaseCode> query,
                                 const std::uint8_t* text, std::uint64_t matched) noexcept {
    while (matched < query.size() && text[matched] == static_cast<std::uint8_t>(query[matched]))
        ++matched;
    return matched;
}

inline std::uint64_t extendMatch(std::span<const BaseCode> query,
                                 detail::ByteSeedSuffix text, std::uint64_t matched) noexcept {
    if (!text.shared) return extendMatch(query, text.first, matched);
    return detail::extendShared(query, text, matched);
}

inline std::uint64_t encodePrefix(const BaseCode* query, unsigned length) noexcept {
    std::uint64_t code = 0;
    for (unsigned i = 0; i < length; ++i)
        code = (code << 2) | static_cast<unsigned>(query[i]);
    return code;
}

} // namespace

KrinonSeedSearch::KrinonSeedSearch(std::shared_ptr<const SuffixArrayIndex> index,
    std::shared_ptr<const GenomeReferenceData> reference,
    std::shared_ptr<const KrinonSearchExtension> extension, SeedConfig config)
    : index_(std::move(index)), reference_(std::move(reference)),
      extension_(std::move(extension)), config_(config),
      forward_(reinterpret_cast<const std::uint8_t*>(reference_->storage().forward.data())),
      shared_length_(0), synthetic_length_(reference_->synthetic().size()),
      lcp_(extension_->lcp().data()) {
#ifndef KRINON_COPY_FORWARD_SEED_TEXT
    const auto forward = reference_->storage().forward;
    // An uncapped query contains canonical bases, so padding forces a mismatch by its last byte.
    // The reference also has 20 trailing guard bytes, even for an empty synthetic segment.
    if (!config_.seedSearchLmax && !forward.empty() && forward.back() == BaseCode::GenomePadding)
        shared_length_ = forward.size();
#endif
    const auto* mode = std::getenv("KRINON_SEED_REVERSE");
    const std::string_view requested = mode ? mode : "shared";
    // Shared comparisons require canonical queries and a verified prefix.
    // A finite suffix sort can break the latter assumption for long queries.
    const char* fallback = nullptr;
    if (requested != "shared") fallback = requested == "copy" ? "none" : "invalid_mode";
    else if (config_.seedSearchLmax) fallback = "capped";
    else if (!shared_length_) fallback = "unshared_forward";
    else if (index_->suffixLengthMax() != UINT32_MAX) fallback = "truncated_suffix";
    if (fallback) copyPhysicalText();
    std::fprintf(stderr, "KRINON_SEED_REVERSE requested=%s actual=%s reason=%s saved_bytes=%" PRIu64 "\n",
        requested == "shared" ? "shared" : requested == "copy" ? "copy" : "invalid",
        genome_ ? "copy" : "shared", fallback ? fallback : "none",
        genome_ ? std::uint64_t{0} : index_->physicalLength() - shared_length_);
    if (const auto mask = extension_->layerMask())
        std::fprintf(stderr, "KRINON_LAYER group=%u\n", mask);
    if (reuseSeeds && !config_.seedSearchLmax && !config_.ordered_multihits)
        sparse_.load(*index_, *reference_, *extension_);
}

void KrinonSeedSearch::copyPhysicalText() {
    const auto bytes = index_->physicalLength() - shared_length_;
    genome_ = std::make_unique_for_overwrite<std::uint8_t[]>(bytes);
    // Match the core SA's physical coordinates once, before workers start.
    // Each forward/reverse segment ends with the existing 20-base separator.
    auto* destination = genome_.get();
    for (const auto bases : {reference_->storage().forward, reference_->synthetic()}) {
        if (!shared_length_ || bases.data() != reference_->storage().forward.data()) {
            std::memcpy(destination, bases.data(), bases.size());
            destination += bases.size();
        }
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
}

KrinonSeedSearch::Match KrinonSeedSearch::longest(std::span<const BaseCode> query,
                                                  Occurrence known_hit,
                                                  std::uint64_t* adjacent_lcp_bound) const {
    const auto& suffixes = index_->suffixArray();

    const auto k = extension_->config().kmer_bases;
    SuffixInterval domain{0, suffixes.size()};
    auto search = domain;
    EndpointLengths exact;
    std::uint64_t known = 0;
    const auto length = static_cast<unsigned>(std::min<std::size_t>(query.size(), k));
    const auto bucket_code = encodePrefix(query.data(), length) << (2 * (k - length));
    const auto directory = extension_->entry(bucket_code);
    // Converted rows replace the 16 original sample keys. A layer probe can leave a bracket for
    // ordinary search. Restore the optional update at every exit once the final rank and match
    // length are known.
    bool restoreBound = false;
    const auto finish = [&](Match result) {
        if (restoreBound)
            lanes::restoreSampleBound(query, directory, result.length, result.suffixes,
                                      domain.end == domain.begin + 1, lcp_, *adjacent_lcp_bound);
        return result;
    };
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
        if (bucket.end - bucket.begin == 1) {
            if (adjacent_lcp_bound) *adjacent_lcp_bound = k - 1;
            if (query.size() == k) return {k, bucket};
            if (known_hit.length) return {known_hit.length, bucket};
            const auto text = rankedTextAt(suffixes[bucket.begin]);
            return {extendMatch(query, text, known), bucket};
        }
        if (query.size() == k) return {k, bucket};
        const auto samples = extension_->config().samples_per_bucket;
        const auto count = bucket.end - bucket.begin;
        if (extension_->alignedRows()) {
            // Capped and long queries and unrepresented large buckets
            // use the entire ordinary SA interval.
            if (!config_.seedSearchLmax && query.size() <= 255 &&
                (extension_->shortRow(count) || extension_->deepRow(count))) {
                restoreBound = adjacent_lcp_bound && !config_.ordered_multihits &&
                               count <= config_.seedMultimapNmax &&
                               (extension_->layerMask() & layer::group(count));
                const auto result = probeRow(query, known_hit, bucket_code, domain, search, known,
                                             exact, adjacent_lcp_bound);
                if (result.length) return finish(result);
            }
        } else if (const auto* rows = extension_->shortSamples(); rows && count > samples) {
            constexpr auto bases = KrinonShortSamples::bases;
            const auto length = std::min<std::size_t>(bases, query.size() - k);
            unsigned tail = 0;
            for (unsigned j = 0; j < length; ++j) tail = (tail << 2) | unsigned(query[k + j]);
            const auto shift = 2 * (bases - length);
            const auto low = tail << shift;
            const auto [below, through] = sampleBounds(rows[bucket_code], low, low | ((1u << shift) - 1));
            // A noncanonical reference symbol pads the rest of a key with T.
            // A matching prefix ending in any other base is therefore real.
            // Its full interval reaches only as far as the adjacent LCPs allow.
            if (below < through && (tail & 3) != 3 && count <= 128) {
                const auto matched = k + length;
                auto first = bucket.begin + below * count / 16;
                auto last = bucket.begin + (through - 1) * count / 16 + 1;
                while (first > bucket.begin && lcp_[first] >= matched) --first;
                while (last < bucket.end && lcp_[last] >= matched) ++last;
                search = {first, last};
                if (matched == query.size() && last - first <= config_.seedMultimapNmax)
                    return {matched, search};
                if (last == first + 1) {
                    if (known_hit.length >= matched) return {known_hit.length, search};
                    auto shared = matched;
                    const auto text = textAt(suffixes[first]);
                    while (shared < query.size() && text[shared] == static_cast<std::uint8_t>(query[shared]))
                        ++shared;
                    return {shared, search};
                }
            } else {
                // Keep both outer samples. The best partial match can lie
                // on either side, including a noncanonical T collision.
                const auto left = below ? below - 1 : 0;
                const auto right = std::max(1u, through);
                search.begin = bucket.begin + left * count / 16;
                search.end = right == 16 ? bucket.end : bucket.begin + right * count / 16 + 1;
                // The first differing digit is a mismatch. T padding preserves or raises the left
                // key. On the right, padding can mimic a shared T only when both that T and the
                // mismatch lie in a trailing run of T bases.
                if (below == through && below && through < 16) {
                    const auto& keys = rows[bucket_code].keys;
                    if ((keys[right] & 15) != 15) {
                        exact.left = k + (KrinonShortSamples::bits - std::bit_width(keys[left] ^ low)) / 2;
                        exact.right = k + (KrinonShortSamples::bits - std::bit_width(keys[right] ^ low)) / 2;
                    }
                }
            }
        } else if (count > samples) {
            const auto sampled = extension_->sampleBucket(bucket_code);
            const auto length = std::min<std::size_t>(16, query.size() - k);
            const auto tail = encodePrefix(query.data() + k, static_cast<unsigned>(length));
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
            // Include the right sampled suffix. It may be the sole witness of the longest partial
            // match when the query tail falls between keys.
            search.end = right == samples ? bucket.end :
                bucket.begin + right * count / samples + 1;

        }
    }

    // A shifted prefix ends at the same mismatch or read boundary. Locate its coordinate directly.
    // If a neighbor shares the entire prefix, use the full search to handle extensions, ties and
    // truncation.
    if (known_hit.length && search.end - search.begin <= 24) {
        const auto [position, length] = known_hit;
        for (auto rank = search.begin; rank < search.end; ++rank) {
            if (suffixes[rank] != position) continue;
            if ((rank == domain.begin || lcp_[rank] < length) &&
                (rank + 1 == domain.end || lcp_[rank + 1] < length))
                return finish({length, {rank, rank + 1}});
            break;
        }
    }

    // Keep both bracket endpoints, then resolve the two adjacent suffixes.
    auto lower = search.begin, upper = search.end - 1;
    auto lower_equal = exact.left ? exact.left : known;
    auto upper_equal = exact.right ? exact.right : known;
    std::uint64_t best_rank = lower;
    std::uint64_t best_length = 0;
    while (upper - lower > 1) {
        const auto middle = lower + (upper - lower) / 2;
        const auto text = rankedTextAt(suffixes[middle]);
        const auto matched = extendMatch(query, text, std::min(lower_equal, upper_equal));
        if (matched == query.size()) {
            best_length = matched;
            best_rank = middle;
            break;
        }
        const bool go_right = text[matched] < static_cast<std::uint8_t>(query[matched]);
        // If the next suffix on the query side loses this prefix, the
        // remaining binary search must select this very rank. A strict
        // inequality preserves ties and the truncated interval's origin.
        // LCP counts canonical bases only and saturates at 255. A reverse
        // capped query may cross a split, so leave that mode unchanged.
        if (reuseSeeds && matched > known && matched <= 255 && !config_.seedSearchLmax &&
            lcp_[middle + go_right] < matched) {
            best_length = matched;
            best_rank = middle;
            break;
        }
        if (go_right) {
            lower = middle;
            lower_equal = matched;
        } else {
            upper = middle;
            upper_equal = matched;
        }
    }
    if (best_length == 0) {
        // Endpoints moved by the binary search already have an exact
        // mismatch position. Only the original endpoints need probing.
        if (!exact.left && (!reuseSeeds || lower == search.begin)) {
            const auto left = rankedTextAt(suffixes[lower]);
            lower_equal = extendMatch(query, left, lower_equal);
        }
        if (lower_equal == query.size()) {
            best_length = lower_equal;
            best_rank = lower;
        } else {
            if (!exact.right && (!reuseSeeds || upper == search.end - 1)) {
                const auto right = rankedTextAt(suffixes[upper]);
                upper_equal = extendMatch(query, right, upper_equal);
            }
            best_length = std::max(lower_equal, upper_equal);
            best_rank = lower_equal == best_length ? lower : upper;
        }
    }
    return finish(expandMatch(best_length, best_rank, domain, known));
}

// A nonzero length is a certified answer. Otherwise the caller searches the
// remaining bracket and uses the full domain for LCP expansion.
inline KrinonSeedSearch::Match KrinonSeedSearch::probeRow(
    std::span<const BaseCode> query, Occurrence known_hit, std::uint64_t bucket_code,
    SuffixInterval& domain, SuffixInterval& search, std::uint64_t& known,
    EndpointLengths& exact, std::uint64_t* adjacent_lcp_bound) const {
    const auto bucket = domain;
    const auto count = static_cast<unsigned>(bucket.end - bucket.begin);
    const auto& suffixes = index_->suffixArray();
    if (extension_->deepRow(count)) {
        const auto probe = deep::descend(extension_->alignedRow(bucket_code),
                                         extension_->deepTable(), query, count);
        const auto rank = bucket.begin + probe.offset;
        if (probe.verify) {
            if (probe.count == 1) {
                const auto matched = known_hit.length > probe.last ? known_hit.length :
                    extendMatch(query, rankedTextAt(suffixes[rank]), known);
                if (matched > probe.last) {
                    if (adjacent_lcp_bound) *adjacent_lcp_bound = probe.last;
                    return {matched, {rank, rank + 1}};
                }
                return expandMatch(matched, rank, domain, known);
            }
            // The next split lies beyond the query, so this subtree contains exactly the full
            // matches.
            const auto matched = known_hit.length == query.size() ? known_hit.length :
                extendMatch(query, rankedTextAt(suffixes[rank]), known);
            if (matched == query.size() && probe.count <= config_.seedMultimapNmax)
                return {matched, {rank, rank + probe.count}};
            return expandMatch(matched, rank, domain, known);
        }
        // A terminal character or an unresolved large subtree requires
        // the ordinary bracket search. Keep the original LCP domain.
        search = {rank, rank + probe.count};
        return {};
    }
    const auto* row = extension_->alignedRow(bucket_code);
    std::uint16_t recovered[lanes::capacity];
    if (extension_->layerMask() & layer::group(count)) {
        if (count > config_.seedMultimapNmax || config_.ordered_multihits) {
            // Preserve the old probe order for truncated or ordered results.
            // Resolve the strand at the SA start, before applying the offset.
            for (unsigned i = 0; i < lanes::capacity; ++i) {
                const auto rank = bucket.begin + lanes::offset(i, count);
                recovered[i] = lanes::sampleKey(rankedTextAt(suffixes[rank]));
            }
            row = reinterpret_cast<const std::uint8_t*>(recovered);
        } else {
            const unsigned length = query.size() - lanes::k;
            const unsigned digits = std::min(4u, length);
            const unsigned key = encodePrefix(query.data() + lanes::k, digits) << (8 - 2*digits);
            const auto hit = layer::lookup(row, count, key, length);
            const auto start = bucket.begin + hit.first;
            const auto width = hit.end - hit.first;
            known = lanes::k + hit.matched;
            domain = search = {start, start + width};
            if (hit.complete) return {known, domain};
            if (width == 1) {
                const auto matched = known_hit.length >= known ? known_hit.length :
                    extendMatch(query, rankedTextAt(suffixes[start]), known);
                return {matched, domain};
            }
            if (width <= 8) {
                const auto result = layer::scan(width, known, query.size(), lcp_ + start,
                    [&](unsigned i, unsigned offset) {
                        return extendMatch(query, rankedTextAt(suffixes[start + i]), offset);
                    });
                return {result.matched, {start + result.first, start + result.end}};
            }
            return {};
        }
    }
    const auto n = std::min<unsigned>(lanes::tail, query.size() - lanes::k);
    const unsigned tail = encodePrefix(query.data() + lanes::k, n);
    const auto keys = lanes::completions(tail, n);
    const auto low = keys.first;
    const auto valid = std::min<unsigned>(count, lanes::capacity);
    const auto [first, end] = lanes::bounds(row, valid, low, keys.end - 1);
    if (count > lanes::capacity) {
        if (first < end && lanes::exactPrefix(tail)) {
            // Both sampled ranks genuinely share the query prefix. The
            // neighboring unequal samples are at most eight ranks away.
            const auto through = lanes::k + n;
            auto lo = bucket.begin + lanes::offset(first, count);
            auto hi = bucket.begin + lanes::offset(end - 1, count) + 1;
            while (lo > bucket.begin && lcp_[lo] >= through) --lo;
            while (hi < bucket.end && lcp_[hi] >= through) ++hi;
            search = {lo, hi};
            if (hi - lo == 1) {
                if (adjacent_lcp_bound) *adjacent_lcp_bound = through - 1;
                if (through == query.size()) return {through, search};
                const auto matched = known_hit.length >= through ? known_hit.length :
                    extendMatch(query, rankedTextAt(suffixes[lo]), through);
                return {matched, search};
            }
            if (hi - lo <= config_.seedMultimapNmax) {
                if (through == query.size()) {
                    return {through, search};
                }
                domain = search;
                known = through;
            }
            // Above the limit, only narrow the binary search. Keep the
            // original domain and LCP cutoff for the count passed to store().
            return {};
        }
        const auto range = lanes::bracket({first, end}, count);
        search = {bucket.begin + range.first, bucket.begin + range.end};
        if (first == end) {
            // The lower key's matching prefix consists of real bases. On the right, a trailing TT
            // can hide a separator. Verify a surviving right endpoint against the text.
            if (first) exact.left = lanes::prefixLength(low, lanes::keyAt(row, first - 1));
            if (end < valid) {
                const auto key = lanes::keyAt(row, end);
                if (!lanes::paddedSuccessor(key))
                    exact.right = lanes::prefixLength(low, key);
            }
            // Sample zero represents the first suffix. Both endpoints name it, even when the key
            // needs verification.
            if (!first) {
                const auto matched = exact.right ? exact.right :
                    extendMatch(query, rankedTextAt(suffixes[search.begin]), known);
                return expandMatch(matched, search.begin, domain, known);
            }
        }
    } else if (first == end) {
        // T padding fills all remaining digits with the maximal value. A smaller predecessor
        // therefore has a real common prefix.
        auto rank = bucket.begin + first;
        unsigned best = 0;
        if (first) {
            --rank;
            best = lanes::prefixLength(low, lanes::keyAt(row, first - 1));
        }
        if (end < valid) {
            const auto key = lanes::keyAt(row, end);
            auto length = lanes::prefixLength(low, key);
            if (length > best && lanes::paddedSuccessor(key))
                length = extendMatch(query, rankedTextAt(suffixes[bucket.begin + end]), known);
            if (length > best) {
                best = length;
                rank = bucket.begin + end;
            }
        }
        return expandMatch(best, rank, domain, known);
    } else {
        const auto rank = bucket.begin + first;
        const auto through = lanes::k + n;
        if (end == first + 1) {
            // Any real match covering this prefix has this rank,
            // even if some T digits could have been padding.
            const auto matched = known_hit.length >= through ? known_hit.length :
                extendMatch(query, rankedTextAt(suffixes[rank]), known);
            if (matched >= through) {
                if (adjacent_lcp_bound) *adjacent_lcp_bound = through - 1;
                return {matched, {rank, rank + 1}};
            }
        }
        if (lanes::exactPrefix(tail)) {
            // Padding fills the remaining digits with T. A final A, C or G proves the entire
            // compared prefix.
            search = {rank, bucket.begin + end};
            // Above the cutoff retain k as the proven length so
            // ordinary LCP expansion stops at the original count.
            if (end - first <= config_.seedMultimapNmax) {
                domain = search;
                if (through == query.size()) return {through, domain};
                known = through;
            }
        } else {
            // A saturated key can sort just above the best real
            // candidate. Keep both neighbors until verified.
            const auto range = lanes::bracket({first, end}, count);
            search = {bucket.begin + range.first, bucket.begin + range.end};
        }
    }
    return {};
}

KrinonSeedSearch::Match KrinonSeedSearch::expandMatch(std::uint64_t best_length, std::uint64_t best_rank,
                                                      SuffixInterval domain, std::uint64_t known) const {
    if (best_length == 0) return {};
    if (known && best_length == known) return {best_length, domain};
    auto begin = best_rank, end = best_rank + 1;
    // Long merged queries complete their interval in the ordered walk.
    // For shorter matches each LCP byte suffices.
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
    auto begin = match.suffixes.begin, end = match.suffixes.end;
    for (std::size_t i = 0; i < prefixes.size(); ++i) {
        const auto requested = length - i * stride;
        if (requested > match.length) {
            prefixes[i] = {};
            continue;
        }
        // Shorter prefixes contain this interval, so exceeding the limit filters every remaining
        // prefix as well.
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
    std::uint64_t offset, unsigned direction, MateId mate_id, std::uint64_t piece_limit,
    unsigned sa_shift) const {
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
    if (out.pieces.size() == piece_limit) return false;
    out.pieces.insert(out.pieces.begin() + position,
        {offset, match.length, direction, count, match.suffixes.begin,
         match.suffixes.end - 1, static_cast<unsigned>(mate_id), sa_shift});
    if (count == 1) counters.max_unique_length = std::max(counters.max_unique_length, match.length);
    else if (counters.min_multimaps == 0 || count < counters.min_multimaps) {
        counters.min_multimaps = count;
        counters.min_multimap_length = match.length;
    }
    return true;
}

Status KrinonSeedSearch::search(const MappingRead& read, SuffixSeedSearchResult& out) const {
    return searchImpl(read, out, false);
}

Status KrinonSeedSearch::searchImpl(const MappingRead& read, SuffixSeedSearchResult& out,
                                    bool for_single_windows, FirstMateCache* cache,
                                    std::optional<unsigned> paired_bins) const {
    return searchKernel<false>(read, out, for_single_windows, cache, paired_bins);
}

Status KrinonSeedSearch::searchOrdered(const MappingRead& read, SuffixSeedSearchResult& out) const {
    return searchKernel<true>(read, out, false, nullptr, {});
}

template<bool Ordered>
Status KrinonSeedSearch::searchKernel(const MappingRead& read, SuffixSeedSearchResult& out,
                                      bool for_single_windows, FirstMateCache* cache,
                                      std::optional<unsigned> paired_bins) const {
    const bool cached = cache && std::exchange(cache->valid, false);
    out.findSplits(read, config_);
    const auto length = read.budget.legacy_Lread;
    if (length == 0) {
        out.pieces.clear();
        return std::monostate{};
    }
    auto& counters = out.counters;
    auto splits = index_->suffixArray().empty() ? std::span<const SplitSegment>{} : std::span<const SplitSegment>(out.splits);
    const auto spacing = std::min(config_.seedSearchStartLmax,
        static_cast<std::uint64_t>(config_.seedSearchStartLmaxOverLread * (length - 1)));
    // In uncapped searches every R2 offset follows the spacer. Sorting by offset in store()
    // preserves the complete R1 prefix across later splits.
    const bool eligible = cache && read.mates.size() == 2 && !config_.seedSearchLmax &&
        !splits.empty() && splits.front().read.begin.value == 0 &&
        splits.front().read.end.value == read.mates[0].clipped_length;
    auto piece_limit = config_.seedPerReadNmax;
    const bool same_layout = eligible && cached && cache->spacing == spacing &&
        cache->paired_bins == paired_bins && cache->sequence.size() == read.mates[0].clipped_length;
    const bool reuse_first = same_layout &&
        std::equal(cache->sequence.begin(), cache->sequence.end(), read.encoded[0].begin());
#ifndef KRINON_RECHECK_SECOND_MATE
    // The spacer bounds a complete R2 split. Reuse its initial suffix intervals and walk them
    // normally because piece limits, omissions, counts and offsets depend on the new first mate.
    const bool full_second = eligible && splits.size() == 2 && paired_bins &&
        splits.back().mate == MateId::Second &&
        splits.back().read.begin.value == read.mates[0].clipped_length + 1 &&
        splits.back().read.end.value == length;
    const bool reuse_second = full_second && same_layout &&
        cache->second.size() == read.mates[1].clipped_length &&
        std::equal(cache->second.begin(), cache->second.end(),
                   read.encoded[0].begin() + splits.back().read.begin.value);
#endif
    if (reuse_first) {
        out.pieces.resize(cache->piece_count);
        piece_limit -= cache->omitted;
        const auto longest_split = counters.no_good_piece_length;
        counters = cache->counters;
        counters.no_good_piece_length = longest_split;
        splits = splits.subspan(1);
    } else {
        out.pieces.clear();
    }
    // Scope each cache to one direction of a canonical split. This keeps cached suffixes on one
    // side of the mate spacer.
#ifdef KRINON_KEEP_PAIRED_SEARCH
    const bool reuse_tails = reuseSeeds && read.mates.size() == 1;
#else
    constexpr bool reuse_tails = reuseSeeds;
#endif
    for (const auto& split : splits) {
        const auto first = split.read.begin.value;
        const auto size = split.read.end.value - first;
        if (config_.seedSearchStartLmax && spacing == 0)
            return Failure{ErrorKind::Config, Stage::Seed, read.fragment, 1,
                           "seed start step is zero"};
        const auto starts = config_.seedSearchStartLmax && spacing < size ? size / spacing + 1 : 1;
        const auto stride = size / starts;
        const bool remember = reuse_tails && starts > 1 && size <= CompletedTails::maxLength &&
                              !config_.seedSearchLmax;
        const auto k = extension_->config().kmer_bases;
        bool omit_reverse_first = false;
        Match initial_match[2]{};
        // A freshly proven bound can certify shorter prefixes. Replayed matches require a fresh
        // check of their neighbors.
        std::uint64_t adjacent_bound[2]{size, size};
        bool initial_ready[2]{}, prefixes_ready[2]{};
#if defined(KRINON_KEEP_PAIRED_MIRROR) || defined(KRINON_RECHECK_MIRROR)
        constexpr bool paired_mirror = false;
#else
        const bool paired_mirror = reuse_tails && read.mates.size() == 2 &&
            !config_.seedSearchLmax && size <= 255 && size >= k;
#endif
        const auto resolve_initial = [&](unsigned source) {
            adjacent_bound[source] = size;
#ifndef KRINON_RECHECK_SECOND_MATE
            if (reuse_second && first && cache->ready[source]) {
                initial_match[source] = cache->initial[source];
                initial_ready[source] = true;
                return;
            }
#endif
            const auto source_origin = source ? length - first - size : first;
            Occurrence known_hit{};
#ifndef KRINON_RECHECK_MIRROR
            // Reflect a whole canonical hit between the ordinary strands separated by 20 padding
            // bases. This proves the match length at one coordinate. Reverse suffix ranks require
            // their own lookup.
            if (source == 1 && (paired_mirror || (for_single_windows && remember && size >= k)) &&
                initial_ready[0] && initial_match[0].length == size) {
                const auto p = index_->suffixArray()[initial_match[0].suffixes.begin];
                const auto end = 2 * reference_->storage().forward.size() + 20;
                if (p < end) known_hit = {end - p - size, size};
            }
#endif
            initial_match[source] = longest(
                std::span(read.encoded[source ? 2 : 0]).subspan(source_origin, size),
                known_hit, &adjacent_bound[source]);
            initial_ready[source] = true;
        };
        const auto shortest = size - (starts - 1) * stride;
        const auto& sa = index_->suffixArray();
        const auto unique = [&](unsigned source) {
            const auto& m = initial_match[source];
            const auto [lo, hi] = m.suffixes;
            return m.length == size && hi == lo + 1 &&
                (adjacent_bound[source] < shortest ||
                 ((!lo || lcp_[lo] < shortest) && (hi == sa.size() || lcp_[hi] < shortest)));
        };
        // A whole ordinary hit guarantees a reverse complement. If adjacent suffixes in the
        // reverse bucket share less than the shortest prefix, that occurrence is unique.
        const auto unique_mate = [&] {
            if (!paired_bins || *paired_bins >= 64 || read.mates.size() != 2 ||
                !remember || size > 255 || !stride || shortest < k ||
                shortest <= config_.seedMapMin || !config_.seedMultimapNmax ||
                !unique(0)) return false;
            const auto interval = read.mates[static_cast<unsigned>(split.mate)].combined_forward_interval;
            if (interval.begin.value != first || interval.end.value != first + size) return false;
            const auto p = sa[initial_match[0].suffixes.begin];
            const auto real = reference_->storage().forward.size();
            if (p >= 2 * real + 20) return false;
            const auto g = p < real ? p : 2 * real + 20 - p - size;
            if ((g >> *paired_bins) != ((g + size - 1) >> *paired_bins)) return false;
            if (sparse_.unique(2 * real + 20 - p - size, shortest)) return true;
            const auto reverse = read.encoded[2].data() + (length - first - size);
            std::uint64_t code = 0;
            for (unsigned i = 0; i < k; ++i)
                code = (code << 2) | static_cast<unsigned>(reverse[i]);
            const auto bucket = extension_->entry(code);
            if (bucket.count && bucket.count <= 64 &&
                std::none_of(lcp_ + bucket.begin + 1, lcp_ + bucket.begin + bucket.count,
                    [&](auto common) { return common >= shortest; })) return true;
            resolve_initial(1);
            return unique(1);
        };
        bool complete = false;
        for (unsigned direction = 0; direction != 2 && !complete; ++direction) {
            const auto origin = direction ? length - first - size : first;
            const auto sequence = std::span(read.encoded[direction ? 2 : 0]);
            CompletedTails tails;
            std::uint64_t covered = 0;
            std::uint64_t start = 0;
#ifndef KRINON_KEEP_PAIRED_REVERSE_WALK
            // STAR's omit condition includes the split offset. For mate 2 a
            // full hit still counts in reverse, even if store deduplicates it.
            // Replay that one-step walk using the interval found for prefixes.
            if (direction && paired_mirror && !omit_reverse_first &&
                initial_ready[1] && initial_match[1].length == size) {
                if (!store(out, initial_match[1], first, direction, split.mate, piece_limit))
                    return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                   "seedPerReadNmax exceeded"};
                covered = size;
                start = 1;
            }
#endif
            for (; start < starts; ++start) {
                const auto initial = start * stride;
                auto consumed = initial;
                if (!(direction && start == 0 && omit_reverse_first)) {
                    // An opposite-strand prefix spans the same hits in a potentially
                    // different order. Ordered queries reuse only same-direction tails.
                    if (!Ordered && covered >= size - initial && config_.seedMapMin < size - initial) {
                        const auto source = direction ^ 1;
                        if (!prefixes_ready[source]) {
                            if (paired_bins && direction == 0 && start == 1 &&
                                2 * (starts - 1) <= piece_limit - out.pieces.size() && unique_mate()) {
                                // Each end contributes starts - 1 distinct shorter pieces. A
                                // reverse whole hit at a positive offset contributes to the count
                                // before coordinate deduplication, which keeps the original slot.
                                const auto omitted = 2 * (starts - 1);
                                piece_limit -= omitted;
                                counters.unique_alignments += omitted + (first != 0);
                                counters.all_alignments += omitted + (first != 0);
                                complete = true;
                                break;
                            }
                            // If both shortest end pieces are unique, every longer end piece
                            // contains one of them and belongs to the whole ordinary match.
                            // Adjacent LCP values suffice to certify uniqueness.
                            if (for_single_windows && remember && direction == 0 && start == 1 &&
                                size == length && size <= 255 && 2 * starts <= config_.seedPerReadNmax &&
                                length >= config_.outFilterMatchNmin && unique(0)) {
                                const auto p = sa[initial_match[0].suffixes.begin];
                                const auto end = 2 * reference_->storage().forward.size() + 20;
                                if (p < end) {
                                    if (sparse_.unique(end - p - size, shortest)) return std::monostate{};
                                    if (!initial_ready[source]) resolve_initial(source);
                                    if (unique(1)) return std::monostate{};
                                }
                            }
                            if (!initial_ready[source]) resolve_initial(source);
                            out.prefixes[source].resize(starts);
                            preparePrefixes(initial_match[source], size, stride, out.prefixes[source]);
                            prefixes_ready[source] = true;
                        }
                        // A completed tail is the opposite query's prefix.
                        // A reflected interval has the same coordinates, but the
                        // opposite suffix order can change window truncation.
                        // Only delivered multi-hits need another lookup.
                        const auto& prefix = out.prefixes[source][start];
                        const auto offset = direction ? first : first + initial;
                        const auto count = prefix.end - prefix.begin;
                        const bool ordered = config_.ordered_multihits && count > 1 &&
                            count <= config_.seedMultimapNmax;
                        const auto match = ordered ?
                            longest(sequence.subspan(origin + initial, size - initial)) :
                            Match{prefix.length, {prefix.begin, prefix.end}};
                        if (!store(out, match, offset, ordered ? direction : source, split.mate, piece_limit))
                            return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                           "seedPerReadNmax exceeded"};
                    } else {
                        const auto before = tails.size();
                        std::uint64_t completed = 0;
                        while (consumed + config_.seedMapMin < size) {
                            if (remember && tails.visit(consumed, counters, completed)) break;
                            const auto remaining = size - consumed;
                            Match match;
                            unsigned sa_shift = 0;
                            if (consumed == 0) {
                                if (!initial_ready[direction]) resolve_initial(direction);
                                match = initial_match[direction];
                            } else {
                                const auto& prefix = initial_match[direction];
                                const bool inside = remember && consumed == initial &&
                                    prefix.length >= consumed + extension_->config().kmer_bases;
                                Occurrence known_hit{};
                                if (inside) known_hit = {index_->suffixArray()[prefix.suffixes.begin] + consumed,
                                                        prefix.length - consumed};
                                if (!Ordered && (for_single_windows || paired_bins) && inside &&
                                    prefix.suffixes.end == prefix.suffixes.begin + 1 &&
                                    known_hit.length >= 22 && sparse_.unique(known_hit.position, known_hit.length)) {
                                    // The same mismatch or query end stops this shifted suffix.
                                    // Uniqueness rules out both longer and tied matches.
                                    match = {known_hit.length, prefix.suffixes};
                                    sa_shift = static_cast<unsigned>(consumed);
                                } else {
                                    match = longest(sequence.subspan(origin + consumed, remaining), known_hit);
                                }
                            }
                            if (match.length == 0)
                                return Failure{ErrorKind::Index, Stage::Seed, read.fragment, 1,
                                               "zero-length seed would not advance"};
#ifndef KRINON_KEEP_SHORT_MERGED_SEEDS
                            if constexpr (Ordered) {
                                // LCP bytes saturate at 255. Only neighboring suffixes
                                // sharing all 255 bases can extend this long interval.
                                if (match.length > 255) {
                                    const auto query = sequence.subspan(origin + consumed, match.length);
                                    const auto shares = [&](std::uint64_t rank) {
                                        const auto text = rankedTextAt(sa[rank]);
                                        for (std::size_t i = 255; i < query.size(); ++i)
                                            if (text[i] != static_cast<std::uint8_t>(query[i])) return false;
                                        return true;
                                    };
                                    auto& [lo, hi] = match.suffixes;
                                    // Use STAR's range search to bound the work for highly
                                    // repetitive long queries.
                                    constexpr unsigned limit = 32;
                                    while (lo && lcp_[lo] == 255 && hi - lo <= limit && shares(lo - 1)) --lo;
                                    while (hi < sa.size() && lcp_[hi] == 255 && hi - lo <= limit && shares(hi)) ++hi;
                                    if (hi - lo > limit)
                                        return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                                       "long merged seed needs full interval search"};
                                }
                            }
#endif
                            const auto offset = direction ? first + size - consumed - match.length : first + consumed;
                            if (!store(out, match, offset, direction, split.mate, piece_limit, sa_shift))
                                return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                               "seedPerReadNmax exceeded"};
                            if (direction == 0 && start == 0 && consumed == 0 &&
                                first + match.length == size) omit_reverse_first = true;
                            if (match.length == remaining) completed = remaining;
                            consumed += match.length;
                        }
                        // A walk stopping at seedMapMin leaves prior coverage
                        // intact. A complete tail replaces it, even on reuse.
                        if (completed) covered = completed;
                        if (remember) tails.finish(before, counters, completed);
                    }
                }
                if (config_.seedSearchLmax) {
                    const auto available = direction ? first + size - initial : size - initial;
                    const auto requested = std::min(config_.seedSearchLmax, available);
                    const auto match = longest(sequence.subspan(origin + initial, requested));
                    const auto offset = direction ? first + size - initial - match.length : first + initial;
                    if (!store(out, match, offset, direction, split.mate, piece_limit))
                        return Failure{ErrorKind::Capacity, Stage::Seed, read.fragment, 1,
                                       "seedPerReadNmax exceeded"};
                }
            }
        }
#ifndef KRINON_RECHECK_SECOND_MATE
        if (full_second && first && !reuse_second) {
            const auto it = read.encoded[0].begin() + first;
            cache->second.assign(it, it + size);
            for (unsigned src = 0; src != 2; ++src) {
                cache->initial[src] = initial_match[src];
                cache->ready[src] = initial_ready[src];
            }
        }
#endif
        if (eligible && first == 0) {
            cache->piece_count = out.pieces.size();
            cache->paired_bins = paired_bins;
            cache->omitted = config_.seedPerReadNmax - piece_limit;
            cache->counters = counters;
        }
    }
    if (eligible) {
        if (!reuse_first) {
            const auto begin = read.encoded[0].begin();
            cache->sequence.assign(begin, begin + read.mates[0].clipped_length);
            cache->spacing = spacing;
        }
#ifndef KRINON_RECHECK_SECOND_MATE
        if (!full_second) cache->second.clear();
#endif
        cache->valid = true;
    }
    out.setMappingMarker(length, config_);
    return std::monostate{};
}

Result<std::shared_ptr<const ISeedFinder>> makeKrinonSeedFinder(
    const SearchIndexBundle& bundle, std::shared_ptr<const SeedSearchPlan> plan) {
    auto index = std::static_pointer_cast<const SuffixArrayIndex>(bundle.core);
    auto reference = std::static_pointer_cast<const GenomeReferenceData>(bundle.reference);
    auto extension = std::static_pointer_cast<const KrinonSearchExtension>(
        bundle.findExtension(krinon_search_extension_id));
    if (!extension || extension->suffixCount() != index->suffixArray().size() ||
        (extension->alignedRows() && index->suffixLengthMax() < 255))
        return Failure{ErrorKind::Index, Stage::Seed, {}, 1,
                       "seed extension and suffix array have incompatible dimensions"};
    auto search = std::make_unique<KrinonSeedSearch>(index, reference, std::move(extension),
                                                   plan->compatibility_policy);
    auto native_plan = std::make_shared<SeedSearchPlan>(*plan);
    native_plan->delivery.hit_order = HitOrder::BackendNative;
    return makeSuffixSeedFinder(std::move(index), std::move(reference), std::move(native_plan),
                                std::move(search), "krinon-seed-v1");
}

} // namespace krinon::star2711b
