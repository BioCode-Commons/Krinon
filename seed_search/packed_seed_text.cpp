#include "packed_seed_text.hpp"
#include "../common/owned_page_range.hpp"
#include <cerrno>
#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(KRINON_PACKED_PACKER_DISABLE_BMI2)
#include <immintrin.h>
#define KRINON_PACKED_PACKER_BMI2 1
#endif
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace krinon::star2711b::detail {

bool packedPackerHasBmi2() noexcept {
#if defined(KRINON_PACKED_PACKER_BMI2)
    return __builtin_cpu_supports("bmi2");
#else
    return false;
#endif
}

Result<PackedPacker> selectPackedPacker(std::string_view requested, bool supported) {
    if (requested == "scalar") return PackedPacker::Scalar;
    if (requested == "auto") return supported ? PackedPacker::Bmi2 : PackedPacker::Scalar;
    if (requested == "bmi2" && supported) return PackedPacker::Bmi2;
    return Failure{ErrorKind::Config, Stage::Seed, {}, 1,
        requested == "bmi2" ? "KRINON_PACKED_PACKER=bmi2 requires BMI2 support" :
        "KRINON_PACKED_PACKER must be scalar, auto or bmi2"};
}

#if defined(KRINON_PACKED_PACKER_BMI2)
namespace {
enum class Input { Query, Forward, Reverse };
// All wide loads are bounded to eight actual characters. The query clamp is
// unsigned; reverse references are prevalidated 0..5, so signed SSE2 compare
// against four is exact and preserves N/padding. No vector memory halo.
template<Input Kind>
__attribute__((target("bmi2,sse2"), noinline))
void appendBmi2(PackedSeedWriter& writer, std::span<const BaseCode> bases) noexcept {
    std::size_t consumed = 0;
    for (; bases.size() - consumed >= 8; consumed += 8) {
        std::uint64_t word;
        const auto offset = Kind == Input::Reverse ? bases.size() - consumed - 8 : consumed;
        std::memcpy(&word, bases.data() + offset, sizeof(word));
        if constexpr (Kind == Input::Reverse) word = __builtin_bswap64(word);
        if constexpr (Kind != Input::Forward) {
            auto bytes = _mm_cvtsi64_si128(static_cast<long long>(word));
            if constexpr (Kind == Input::Query) bytes = _mm_min_epu8(bytes, _mm_set1_epi8(6));
            else {
                const auto canonical = _mm_cmpgt_epi8(_mm_set1_epi8(4), bytes);
                bytes = _mm_xor_si128(bytes, _mm_and_si128(canonical, _mm_set1_epi8(3)));
            }
            word = static_cast<std::uint64_t>(_mm_cvtsi128_si64(bytes));
        }
        writer.append24(static_cast<std::uint32_t>(_pext_u64(word, 0x0707070707070707ULL)));
    }
    for (; consumed < bases.size(); ++consumed) {
        auto code = static_cast<std::uint8_t>(bases[Kind == Input::Reverse ? bases.size()-1-consumed : consumed]);
        if constexpr (Kind == Input::Query) code = code <= 5 ? code : 6;
        if constexpr (Kind == Input::Reverse) code = code < 4 ? code ^ 3 : code;
        writer.append(code);
    }
}
} // namespace
#endif

void appendPackedSeedReference(PackedSeedWriter& writer, std::span<const BaseCode> bases,
    bool reverse, PackedPacker packer) noexcept {
#if defined(KRINON_PACKED_PACKER_BMI2)
    if (packer == PackedPacker::Bmi2) {
        if (reverse) appendBmi2<Input::Reverse>(writer, bases);
        else appendBmi2<Input::Forward>(writer, bases);
        return;
    }
#else
    (void)packer;
#endif
    if (!reverse) {
        for (const auto base : bases) writer.append(static_cast<std::uint8_t>(base));
    } else {
        for (auto it=bases.rbegin();it!=bases.rend();++it) {
            const auto base=static_cast<std::uint8_t>(*it);
            writer.append(base<4 ? base^3 : base);
        }
    }
}

PackedSeedView packSeedQueryBmi2(std::span<const BaseCode> query,
    std::array<std::uint64_t, packedSeedQueryWords>& storage) noexcept {
#if defined(KRINON_PACKED_PACKER_BMI2)
    PackedSeedWriter writer(storage.data());
    appendBmi2<Input::Query>(writer, query);
    writer.finish();
    return {storage.data(), 0, query.size()};
#else
    return packSeedQuery(query, storage);
#endif
}

PackedSeedLayout packedSeedLayout(std::uint64_t forward_size,
    std::uint64_t synthetic_size, std::uint64_t physical_length) noexcept {
    constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
    if (forward_size > (maximum - 80) / 2 ||
        synthetic_size > (maximum - 80) / 2 - forward_size)
        return {0,0,0,"physical_length_overflow"};
    const auto length = 2 * (forward_size + synthetic_size) + 80;
    if (length != physical_length) return {0,0,0,"physical_length_mismatch"};
    if (length > (maximum - 63) / 3) return {0,0,0,"packed_bits_overflow"};
    const auto words = (3 * length + 63) / 64 + 1;
    if (words > std::numeric_limits<std::size_t>::max() / sizeof(std::uint64_t))
        return {0,0,0,"allocation_size_overflow"};
    return {length, words, words * sizeof(std::uint64_t), nullptr};
}

PackedSeedLayout inspectPackedSeedText(std::span<const BaseCode> forward,
    std::span<const BaseCode> synthetic, std::uint64_t physical_length) noexcept {
    const auto layout = packedSeedLayout(forward.size(), synthetic.size(), physical_length);
    if (!layout) return layout;
    for (const auto bases : {forward, synthetic}) {
        std::uint8_t largest = 0;
        for (const auto base : bases) largest = std::max(largest, static_cast<std::uint8_t>(base));
        if (largest > 5) return {0,0,0,"reference_code_above_5"};
    }
    return layout;
}

PackedSeedText::PackedSeedText(std::span<const BaseCode> forward,
    std::span<const BaseCode> synthetic, PackedSeedLayout layout, PackedPacker packer) : layout_(layout) {
    const auto geometry = packedSeedLayout(forward.size(), synthetic.size(), layout.length);
    if (!layout || !geometry || geometry.words != layout.words || geometry.bytes != layout.bytes)
        throw std::invalid_argument("packed seed layout was not validated");
    const auto started = std::chrono::steady_clock::now();
    words_ = std::make_unique_for_overwrite<std::uint64_t[]>(layout.words);
    const auto* setting = std::getenv("KRINON_INDEX_ANON_HUGE");
    const bool huge = setting && std::strcmp(setting,"1") == 0;
    const auto begin = reinterpret_cast<std::uintptr_t>(words_.get());
    std::uintptr_t page = 0;
    std::pair<std::size_t,std::size_t> advice{};
    const char* outcome = huge ? "unsupported" : "disabled";
    const char* reason = huge ? "platform" : "setting";
    int saved_errno = 0;
    long pid = 0;
    if (huge) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
        pid = static_cast<long>(::getpid());
        const auto size = ::sysconf(_SC_PAGESIZE);
        if (size <= 0) { outcome="skipped"; reason="page_size"; }
        else {
            page=static_cast<std::uintptr_t>(size);
            advice=genomeAdviceRange(begin,layout.bytes,page);
            if (!advice.second) { outcome="skipped"; reason="no_complete_pages"; }
            else if (::madvise(reinterpret_cast<std::uint8_t*>(words_.get()) + advice.first,
                         advice.second,MADV_HUGEPAGE)==0) {
                outcome="advised"; reason="none";
            } else { saved_errno=errno; outcome="fallback"; reason="madvise"; }
        }
#endif
    }
    const auto record = [&](const char* phase) {
        std::fprintf(stderr,"packed_seed_genome_advice phase=%s pid=%ld buffer_begin=%" PRIuPTR
            " buffer_bytes=%" PRIu64 " physical_bases=%" PRIu64 " page_bytes=%" PRIuPTR
            " advice_begin=%" PRIuPTR " advice_bytes=%zu outcome=%s reason=%s errno=%d\n",
            phase,pid,begin,layout.bytes,layout.length,page,begin+advice.first,advice.second,
            outcome,reason,saved_errno);
    };
    record("before_init");
    PackedSeedWriter writer(words_.get());
    for (const auto bases : {forward, synthetic}) {
        appendPackedSeedReference(writer, bases, false, packer);
        for (unsigned i=0;i<20;++i) writer.append(5);
        appendPackedSeedReference(writer, bases, true, packer);
        for (unsigned i=0;i<20;++i) writer.append(5);
    }
    writer.finish();
    record("ready");
    std::fprintf(stderr,"packed_seed_genome_init_seconds=%.9f\n",
        std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count());
}

} // namespace krinon::star2711b::detail
