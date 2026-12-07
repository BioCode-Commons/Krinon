#include "krinon_splice_scan.hpp"
#include "krinon_state.hpp"

#include <bit>
#include <cstdlib>
#include <iostream>
#include <limits>

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__)) && !defined(KRINON_SPLICE_SCAN_DISABLE_AVX2)
#define KRINON_SPLICE_AVX2 1
#include <immintrin.h>
#else
#define KRINON_SPLICE_AVX2 0
#endif

namespace krinon::star2711b::krinon_stitch::splice_scan {
namespace {
Score penaltyFor(const Input& in, int code) {
    return code == 0 ? in.noncanonical : code <= 2 ? 0 : code <= 4 ? in.gcag : in.atac;
}
void scalarRange(const Input& in, int scan, int& displacement_score, Output& out) {
    const auto r = [&](int offset) { return in.read[in.read_start + offset]; };
    const auto donor = [&](int offset) { return in.genome[in.donor_start + offset]; };
    const auto acceptor = [&](int offset) { return in.genome[in.acceptor_start + offset]; };
    do {
        displacement_score += (r(scan) == donor(scan) && r(scan) != acceptor(scan));
        displacement_score -= (r(scan) != donor(scan) && r(scan) == acceptor(scan));
        int code = -1;
        Score penalty = 0;
        if (in.intron) {
            code = spliceMotif(donor(scan + 1), donor(scan + 2), acceptor(scan - 1), acceptor(scan));
            penalty = penaltyFor(in, code);
        }
        const auto candidate = displacement_score + penalty;
        if (candidate > out.best) { out.best = candidate; out.split = scan; out.motif = code; out.selected_penalty = penalty; }
        ++scan;
    } while (scan < in.end);
}

#if KRINON_SPLICE_AVX2
// Validate integer indices before constructing any pointer, including the
// motif's one-base left and two-base right halo. No padding assumption.
bool interval(std::size_t size, std::uint64_t base, std::int64_t lo, std::int64_t hi,
              std::size_t& first) {
    const auto index = [base, size](std::int64_t offset, std::uint64_t& result) {
        if (offset < 0) {
            const auto distance = std::uint64_t(-offset);
            if (distance > base) return false;
            result = base - distance;
        } else {
            if (base > std::numeric_limits<std::uint64_t>::max() - std::uint64_t(offset)) return false;
            result = base + std::uint64_t(offset);
        }
        return result < size;
    };
    std::uint64_t left, right;
    if (!index(lo, left) || !index(hi, right)) return false;
    first = static_cast<std::size_t>(left);
    return true;
}
struct Indices { std::size_t read, donor, acceptor; };
bool eligible(const Input& in, std::int64_t count, Indices& indices) {
    if (count > 32767) return false;
    for (const auto penalty : {Score(0), in.noncanonical, in.gcag, in.atac}) {
        if (std::int64_t(penalty) - count < -32768 || std::int64_t(penalty) + count > 32767)
            return false;
    }
    const auto last = std::int64_t(in.begin) + count - 1;
    std::size_t unused;
    if (!interval(in.read.size(), in.read_start, in.begin, last, indices.read) ||
        !interval(in.genome.size(), in.donor_start, in.begin, last, indices.donor) ||
        !interval(in.genome.size(), in.acceptor_start, in.begin, last, indices.acceptor)) return false;
    return !in.intron ||
        (interval(in.genome.size(), in.donor_start, std::int64_t(in.begin) + 1, last + 2, unused) &&
         interval(in.genome.size(), in.acceptor_start, std::int64_t(in.begin) - 1, last, unused));
}

__attribute__((target("avx2"))) Output vectorScan(const Input& in, std::int64_t count, const Indices& ix) {
    const auto* r = in.read.data() + ix.read;
    const auto* d = in.genome.data() + ix.donor;
    const auto* a = in.genome.data() + ix.acceptor;
    Output out;
    int displacement = 0;
    std::int64_t offset = 0;
    const auto load = [](const BaseCode* p) { return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p)); };
    for (; offset + 16 <= count; offset += 16) {
        const auto read = load(r + offset), donor = load(d + offset), acceptor = load(a + offset);
        // Equality masks are -1/0, so acceptor_mask - donor_mask is the
        // exact legacy displacement, even for equal N/padding/spacer bytes.
        auto prefix = _mm256_cvtepi8_epi16(_mm_sub_epi8(_mm_cmpeq_epi8(read, acceptor), _mm_cmpeq_epi8(read, donor)));
        prefix = _mm256_add_epi16(prefix, _mm256_slli_si256(prefix, 2));
        prefix = _mm256_add_epi16(prefix, _mm256_slli_si256(prefix, 4));
        prefix = _mm256_add_epi16(prefix, _mm256_slli_si256(prefix, 8));
        const auto lower_sum = _mm_shuffle_epi8(_mm256_castsi256_si128(prefix), _mm_set1_epi16(0x0f0e));
        prefix = _mm256_add_epi16(prefix, _mm256_inserti128_si256(_mm256_setzero_si256(), lower_sum, 1));
        prefix = _mm256_add_epi16(prefix, _mm256_set1_epi16(static_cast<short>(displacement)));
        displacement = _mm256_extract_epi16(prefix, 15);
        // extract_epi16 is unsigned; preserve the signed carry explicitly.
        if (displacement >= 32768) displacement -= 65536;
        auto candidates = prefix;
        if (in.intron) {
            const auto aa = load(d + offset + 1), bb = load(d + offset + 2);
            const auto cc = load(a + offset - 1), dd = acceptor;
            // Exact byte comparisons ensure all four bases of any accepted
            // motif are canonical; arbitrary bytes cannot alias two-bit codes.
            const auto a0 = _mm_cmpeq_epi8(aa, _mm_set1_epi8(0));
            const auto a1 = _mm_cmpeq_epi8(aa, _mm_set1_epi8(1));
            const auto a2 = _mm_cmpeq_epi8(aa, _mm_set1_epi8(2));
            const auto b1 = _mm_cmpeq_epi8(bb, _mm_set1_epi8(1));
            const auto b3 = _mm_cmpeq_epi8(bb, _mm_set1_epi8(3));
            const auto c0 = _mm_cmpeq_epi8(cc, _mm_set1_epi8(0));
            const auto c2 = _mm_cmpeq_epi8(cc, _mm_set1_epi8(2));
            const auto d1 = _mm_cmpeq_epi8(dd, _mm_set1_epi8(1));
            const auto d2 = _mm_cmpeq_epi8(dd, _mm_set1_epi8(2));
            const auto d3 = _mm_cmpeq_epi8(dd, _mm_set1_epi8(3));
            const auto gt = _mm_and_si128(a2, b3), ct = _mm_and_si128(a1, b3);
            const auto ag = _mm_and_si128(c0, d2), ac = _mm_and_si128(c0, d1);
            const auto common = _mm_or_si128(_mm_and_si128(gt, ag), _mm_and_si128(ct, ac));
            const auto gcag = _mm_or_si128(_mm_and_si128(_mm_and_si128(a2, b1), ag),
                                         _mm_and_si128(ct, _mm_and_si128(c2, d1)));
            const auto atac = _mm_or_si128(_mm_and_si128(_mm_and_si128(a0, b3), ac),
                                         _mm_and_si128(gt, _mm_and_si128(c0, d3)));
            auto penalty = _mm256_set1_epi16(static_cast<short>(in.noncanonical));
            penalty = _mm256_blendv_epi8(penalty, _mm256_setzero_si256(), _mm256_cvtepi8_epi16(common));
            penalty = _mm256_blendv_epi8(penalty, _mm256_set1_epi16(static_cast<short>(in.gcag)), _mm256_cvtepi8_epi16(gcag));
            penalty = _mm256_blendv_epi8(penalty, _mm256_set1_epi16(static_cast<short>(in.atac)), _mm256_cvtepi8_epi16(atac));
            candidates = _mm256_add_epi16(prefix, penalty);
        }
        auto maximum = _mm_max_epi16(_mm256_castsi256_si128(candidates), _mm256_extracti128_si256(candidates, 1));
        maximum = _mm_max_epi16(maximum, _mm_shuffle_epi32(maximum, _MM_SHUFFLE(1,0,3,2)));
        maximum = _mm_max_epi16(maximum, _mm_shuffle_epi32(maximum, _MM_SHUFFLE(2,3,0,1)));
        maximum = _mm_max_epi16(maximum, _mm_shufflelo_epi16(maximum, _MM_SHUFFLE(2,3,0,1)));
        const auto best = static_cast<std::int16_t>(_mm_extract_epi16(maximum, 0));
        if (best > out.best) {
            const auto mask = static_cast<unsigned>(_mm256_movemask_epi8(_mm256_cmpeq_epi16(candidates, _mm256_set1_epi16(best))));
            out.best = best;
            out.split = in.begin + static_cast<int>(offset) + static_cast<int>(std::countr_zero(mask) / 2);
        }
    }
    // Recover the original code and penalty only for the winning vector lane.
    if (in.intron) {
        const auto s = std::int64_t(out.split) - in.begin;
        out.motif = spliceMotif(d[s + 1], d[s + 2], a[s - 1], a[s]);
        out.selected_penalty = penaltyFor(in, out.motif);
    } else out.motif = -1;
    if (offset < count) scalarRange(in, in.begin + static_cast<int>(offset), displacement, out);
    return out;
}
#endif

struct Selection {
    Mode mode = Mode::Scalar;
    const char* error = nullptr;
};
const Selection& selection() {
    static const Selection selected = [] {
        const char* env = std::getenv("KRINON_SPLICE_SCAN");
        const std::string_view requested = env ? env : "scalar";
        const auto parsed = resolveMode(requested, avx2Supported());
        Selection result;
        if (std::holds_alternative<Failure>(parsed)) {
            // These two fixed errors avoid allocating or changing workspace sizes.
            result.error = requested == "avx2" ? "KRINON_SPLICE_SCAN=avx2 requires AVX2 support" :
                "KRINON_SPLICE_SCAN must be scalar, auto or avx2";
        } else {
            result.mode = std::get<Mode>(parsed);
            std::cerr << "KRINON_SPLICE_SCAN requested=" << requested << " actual="
                      << (result.mode == Mode::Avx2 ? "avx2" : "scalar") << '\n';
        }
        return result;
    }();
    return selected;
}
} // namespace

Output scanScalar(const Input& in) {
    Output out;
    int displacement = 0;
    scalarRange(in, in.begin, displacement, out);
    return out;
}
bool avx2Supported() noexcept {
#if KRINON_SPLICE_AVX2
    static const bool available = __builtin_cpu_supports("avx2");
    return available;
#else
    return false;
#endif
}
Output scanAvx2(const Input& in) {
#if KRINON_SPLICE_AVX2
    const auto count = std::max(std::int64_t(1), std::int64_t(in.end) - in.begin);
    Indices indices;
    if (count >= 16 && avx2Supported() && eligible(in, count, indices)) return vectorScan(in, count, indices);
#endif
    return scanScalar(in);
}
Result<Mode> resolveMode(std::string_view requested, bool available) {
    if (requested == "scalar") return Mode::Scalar;
    if (requested == "auto") return available ? Mode::Avx2 : Mode::Scalar;
    if (requested == "avx2" && available) return Mode::Avx2;
    return Failure{ErrorKind::Config, Stage::Stitch, {}, 1,
        requested == "avx2" ? "KRINON_SPLICE_SCAN=avx2 requires AVX2 support" :
        "KRINON_SPLICE_SCAN must be scalar, auto or avx2"};
}
Status initialize() {
    if (selection().error) return Failure{ErrorKind::Config, Stage::Stitch, {}, 1, selection().error};
    return std::monostate{};
}
Output scanConfigured(const Input& in) {
    // Short scans always use scalar: skip both mode and AVX2 eligibility work.
    // Production startup has already validated/logged the selected mode.
    if (std::int64_t(in.end) - in.begin < 16) return scanScalar(in);
    return selection().mode == Mode::Avx2 ? scanAvx2(in) : scanScalar(in);
}
} // namespace krinon::star2711b::krinon_stitch::splice_scan
