#include "krinon_fmd_search.hpp"
#include <algorithm>
#include <cstring>
#include <cerrno>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif
namespace krinon::star2711b {
namespace {
unsigned fmdSearchSetting(){const auto* setting=std::getenv("KRINON_FMD_SEARCH");const std::string_view mode=setting?setting:"rank";
    if(mode!="rank" && mode!="hybrid" && mode!="jump8" && mode!="forward-key")throw std::invalid_argument("KRINON_FMD_SEARCH must be rank, hybrid, jump8 or forward-key");
    std::fprintf(stderr,"KRINON_FMD_SEARCH requested=%.*s actual=%.*s\n",int(mode.size()),mode.data(),int(mode.size()),mode.data());
    return mode=="rank" ? 0 : mode=="hybrid" ? 1 : mode=="jump8" ? 2 : 3;
}
}

KrinonFmdSeedSearch::KrinonFmdSeedSearch(std::shared_ptr<const SuffixArrayIndex> index,
    std::shared_ptr<const GenomeReferenceData> reference,
    std::shared_ptr<const KrinonFmdExtension> extension, SeedConfig config,
    std::shared_ptr<const KrinonFmdJumpKeys> keys)
    : jump_keys_(std::move(keys)), index_(std::move(index)), reference_(std::move(reference)),
      extension_(std::move(extension)), config_(config), mode_(fmdSearchSetting()), popcnt_(detail::fmdHasPopcnt()), hybrid_(mode_!=0), jump_(bool(jump_keys_)), forward_(mode_==3),
      genome_(std::make_unique_for_overwrite<std::uint8_t[]>(index_->physicalLength())) {
    if(mode_>=2 && !jump_keys_)
        throw std::invalid_argument("key-based FMD requires keys-only extension");
    if(jump_keys_ && (jump_keys_->k()!=extension_->config().kmer_bases || jump_keys_->size()!=extension_->suffixCount()))
        throw std::invalid_argument("jump8 keys/FMD dimensions differ");
    if(config_.seedSearchLmax)throw std::invalid_argument("capped search must bind legacy before FMD load");
    std::fprintf(stderr,"KRINON_FMD_RANK actual=%s block_bytes=64 LCP_loaded=0\n",popcnt_ ? "popcnt" : "portable");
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

#define FMD_TARGET
#define FMD_FUNCTION longestPortable
#define FMD_RANK detail::fmdRankPortable
#include "krinon_fmd_search_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_RANK
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define FMD_TARGET __attribute__((target("popcnt")))
#define FMD_RANK detail::fmdRankPopcnt
#else
#define FMD_TARGET
#define FMD_RANK detail::fmdRankPortable
#endif
#define FMD_FUNCTION longestPopcnt
#include "krinon_fmd_search_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_RANK
#define FMD_TARGET
#define FMD_FUNCTION longestHybridPortable
#define FMD_RANK detail::fmdRankPortable
#include "krinon_fmd_hybrid_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_RANK
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define FMD_TARGET __attribute__((target("popcnt")))
#define FMD_RANK detail::fmdRankPopcnt
#else
#define FMD_TARGET
#define FMD_RANK detail::fmdRankPortable
#endif
#define FMD_FUNCTION longestHybridPopcnt
#include "krinon_fmd_hybrid_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_RANK
#define FMD_TARGET
#define FMD_FUNCTION longestJumpPortable
#define FMD_FALLBACK longestHybridPortable
#define FMD_RANK detail::fmdRankPortable
#include "krinon_fmd_jump_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_FALLBACK
#undef FMD_RANK
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define FMD_TARGET __attribute__((target("popcnt")))
#define FMD_RANK detail::fmdRankPopcnt
#else
#define FMD_TARGET
#define FMD_RANK detail::fmdRankPortable
#endif
#define FMD_FUNCTION longestJumpPopcnt
#define FMD_FALLBACK longestHybridPopcnt
#include "krinon_fmd_jump_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_FALLBACK
#undef FMD_RANK
#define FMD_TARGET
#define FMD_FUNCTION longestForwardPortable
#define FMD_FALLBACK longestHybridPortable
#define FMD_RANK detail::fmdRankPortable
#include "krinon_fmd_forward_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_FALLBACK
#undef FMD_RANK
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define FMD_TARGET __attribute__((target("popcnt")))
#define FMD_RANK detail::fmdRankPopcnt
#else
#define FMD_TARGET
#define FMD_RANK detail::fmdRankPortable
#endif
#define FMD_FUNCTION longestForwardPopcnt
#define FMD_FALLBACK longestHybridPopcnt
#include "krinon_fmd_forward_kernel.inc"
#undef FMD_TARGET
#undef FMD_FUNCTION
#undef FMD_FALLBACK
#undef FMD_RANK
KrinonFmdSeedSearch::Match KrinonFmdSeedSearch::longest(std::span<const BaseCode> query,
    std::span<SuffixSeedPrefix> prefixes,std::uint64_t stride) const {
    if(detail::fmdHybridStatistics)return popcnt_ ? longestHybridPopcnt<true,true>(query,prefixes,stride) : longestHybridPortable<true,true>(query,prefixes,stride);
    if(forward_){
        if(detail::fmdSearchStatistics)return popcnt_ ? longestForwardPopcnt<true>(query,prefixes,stride) : longestForwardPortable<true>(query,prefixes,stride);
        return popcnt_ ? longestForwardPopcnt<false>(query,prefixes,stride) : longestForwardPortable<false>(query,prefixes,stride);
    }
    if(jump_){
        if(detail::fmdSearchStatistics)return popcnt_ ? longestJumpPopcnt<true>(query,prefixes,stride) : longestJumpPortable<true>(query,prefixes,stride);
        return popcnt_ ? longestJumpPopcnt<false>(query,prefixes,stride) : longestJumpPortable<false>(query,prefixes,stride);
    }
    if(hybrid_){
        if(detail::fmdSearchStatistics)return popcnt_ ? longestHybridPopcnt<true,false>(query,prefixes,stride) : longestHybridPortable<true,false>(query,prefixes,stride);
        return popcnt_ ? longestHybridPopcnt<false,false>(query,prefixes,stride) : longestHybridPortable<false,false>(query,prefixes,stride);
    }
    if(detail::fmdSearchStatistics)return popcnt_ ? longestPopcnt<true>(query,prefixes,stride) : longestPortable<true>(query,prefixes,stride);
    return popcnt_ ? longestPopcnt<false>(query,prefixes,stride) : longestPortable<false>(query,prefixes,stride);
}
void KrinonFmdSeedSearch::preparePrefixes(std::span<const BaseCode> query,std::uint64_t stride,
    std::span<SuffixSeedPrefix> prefixes) const {
    for(std::size_t i=0;i<prefixes.size();++i)if(prefixes[i].length==UINT64_MAX){
        if(detail::fmdSearchStatistics)++detail::fmdSearchStatistics->short_prefix_queries;
        const auto requested=query.size()-i*stride;const auto match=longest(query.first(requested));
        prefixes[i]=match.length==requested ? SuffixSeedPrefix{requested,match.suffixes.begin,match.suffixes.end} : SuffixSeedPrefix{};
    }
}
bool KrinonFmdSeedSearch::store(SuffixSeedSearchResult& out, Match match,
    std::uint64_t offset, unsigned direction, MateId mate_id) const {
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

Status KrinonFmdSeedSearch::search(const MappingRead& read, SuffixSeedSearchResult& out) const {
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
                                out.prefixes[source].resize(starts);
                                initial_match[source] = longest(std::span(read.encoded[source ? 2 : 0]).subspan(source_origin, size),out.prefixes[source],stride);
                                initial_ready[source] = true;
                            }
                            const auto source_origin = source ? length - first - size : first;
                            preparePrefixes(std::span(read.encoded[source ? 2 : 0]).subspan(source_origin,size),stride,out.prefixes[source]);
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
                                    out.prefixes[direction].resize(starts);
                                    initial_match[direction] = longest(sequence.subspan(origin, size),out.prefixes[direction],stride);
                                    initial_ready[direction] = true;
                                }
                                match = initial_match[direction];
                            } else match = longest(sequence.subspan(origin + consumed, remaining));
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
                    const auto match = longest(sequence.subspan(origin + initial, requested));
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

Result<std::shared_ptr<const ISeedFinder>> makeKrinonFmdSeedFinder(
    const SearchIndexBundle& bundle, std::shared_ptr<const SeedSearchPlan> plan) {
    auto index = std::static_pointer_cast<const SuffixArrayIndex>(bundle.core);
    auto reference = std::static_pointer_cast<const GenomeReferenceData>(bundle.reference);
    auto extension = std::static_pointer_cast<const KrinonFmdExtension>(bundle.findExtension(krinon_fmd_extension_id));
    if (!extension) return Failure{ErrorKind::Config,Stage::Seed,{},1,"missing FMD extension"};
    const auto* setting=std::getenv("KRINON_SEED_GENOME");
    if (setting && std::string_view(setting)!="byte")
        return Failure{ErrorKind::Config,Stage::Seed,{},1,"FMD requires KRINON_SEED_GENOME=byte"};
    if (plan->compatibility_policy.seedSearchLmax)
        return Failure{ErrorKind::Config,Stage::Seed,{},1,"capped seed searches must bind legacy before loading FMD"};
    std::unique_ptr<ISuffixSeedSearch> search;
    try { search=std::make_unique<KrinonFmdSeedSearch>(index,reference,extension,plan->compatibility_policy,
        std::static_pointer_cast<const KrinonFmdJumpKeys>(bundle.findExtension(krinon_fmd_jump_keys_id))); }
    catch(const std::invalid_argument& e) { return Failure{ErrorKind::Config,Stage::Seed,{},1,e.what()}; }
    std::fprintf(stderr,"KRINON_SEED_GENOME requested=byte actual=byte reason=none\n");
    auto native_plan=std::make_shared<SeedSearchPlan>(*plan);
    native_plan->delivery.hit_order=HitOrder::BackendNative;
    return makeSuffixSeedFinder(std::move(index),std::move(reference),std::move(native_plan),
                                std::move(search),"krinon-seed-v1");
}
} // namespace krinon::star2711b
