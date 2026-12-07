#include "splice_pair.hpp"
#include "krinon_search.hpp"
#include "interleaved_test_events.hpp"
#include <chrono>
#include <limits>
namespace krinon::star2711b {
namespace {using Clock=std::chrono::steady_clock;std::uint64_t nanos(Clock::time_point p){return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-p).count();}}
Status KrinonSeedSearch::searchSplicePair(const MappingRead& read, SuffixSeedSearchResult& out, SplicePairProbe& splice) const {
    splice.attempted=splice.accepted=splice.cut_reached=false;
    splice.extra_reverse=splice.reused=splice.unused=false;splice.timing_valid=true;splice.consumed_by=0;
    splice.reason=SplicePairReason::ReadGuard;splice.hit.reset();
    splice.prefix_physical=splice.reverse_length=splice.reverse_begin=splice.reverse_end=splice.reverse_physical=0;
    splice.guard_ns=splice.reverse_ns=splice.callback_ns=splice.remaining_seed_ns=splice.delivery_ns=0;
    auto& audit=splice.old;
    const auto setup=audit.profile?Clock::now():Clock::time_point{};
    auto& probe=audit.whole;
    probe.profile=audit.profile;probe.stop_on_hit=true;
    audit.pair={};
    audit.accepted=audit.attempted=audit.cut_reached=false;audit.hit.reset();audit.reason=AnchorUniqueReason::ReadGuard;
    audit.length=read.budget.legacy_Lread;audit.prefix=audit.raw_begin=audit.raw_end=0;
    audit.guard_ns=audit.callback_ns=audit.remaining_seed_ns=audit.delivery_ns=0;
    if(audit.profile)audit.guard_ns=nanos(setup);
    const auto guard_start=probe.profile?Clock::now():Clock::time_point{};
    probe.hit.reset();probe.guard_ns=probe.remaining_seed_ns=probe.initial_queries=0;
    probe.reason=fullUniqueReadGuard(read,config_);
    if(probe.profile)probe.guard_ns+=nanos(guard_start);
    if(probe.reason!=FullUniqueReason::NoQuery)return search(read,out);
    audit.reason=AnchorUniqueReason::NoQuery;
    Clock::time_point cut{};std::uint64_t guard_before_cut=0;
    struct EndTimer { AnchorUniqueProbe& a; Clock::time_point& cut;std::uint64_t& guard_before; SplicePairProbe& s; Clock::time_point new_cut{};
      ~EndTimer(){a.pair.unused=a.pair.prefetched&&!a.pair.reused;s.unused=s.extra_reverse&&!s.reused;
       const auto added=s.guard_ns+s.reverse_ns+s.callback_ns;
       if(a.profile&&new_cut!=Clock::time_point{}){const auto total=nanos(new_cut);s.timing_valid=total>=added;s.remaining_seed_ns=s.timing_valid?total-added:0;}
       if(a.profile&&cut!=Clock::time_point{}){const auto total=nanos(cut),extra=a.guard_ns-guard_before+a.callback_ns+a.pair.reverse_lookup_ns+added;s.timing_valid=s.timing_valid&&total>=extra;a.remaining_seed_ns=total>=extra?total-extra:0;}}

    } timer{audit,cut,guard_before_cut,splice};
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
                                ++audit.pair.initial_queries[source];
                                KRINON_LOOKUP_SITE(0); initial_match[source] = KRINON_NATURAL_LOOKUP(std::span(read.encoded[source ? 2 : 0]).subspan(source_origin, size));
                                initial_ready[source] = true;
                            }
                            if(source==1&&splice.extra_reverse&&!splice.reused){splice.reused=true;splice.consumed_by=1;}
                            if(source==1&&audit.pair.prefetched&&!audit.pair.reused){audit.pair.reused=true;audit.pair.consumed_by=1;}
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
                                    ++audit.pair.initial_queries[direction];
                                    KRINON_LOOKUP_SITE(1); initial_match[direction] = KRINON_NATURAL_LOOKUP(sequence.subspan(origin, size));
                                    initial_ready[direction] = true;
                                }
                                if(direction==1&&splice.extra_reverse&&!splice.reused){splice.reused=true;splice.consumed_by=2;}
                                if(direction==1&&audit.pair.prefetched&&!audit.pair.reused){audit.pair.reused=true;audit.pair.consumed_by=2;}
                                match = initial_match[direction];
                                if(direction==0 && start==0 && first==0 && consumed==0) {
                                    ++probe.initial_queries;
                                    const auto before=probe.profile?Clock::now():Clock::time_point{};
                                    if(out.splits.size()!=1 || size!=length)probe.reason=FullUniqueReason::Split;
                                    else if(match.length!=length)probe.reason=FullUniqueReason::Partial;
                                    else if(match.suffixes.end-match.suffixes.begin!=1)probe.reason=FullUniqueReason::Multiple;
                                    else {
                                        FullUniqueHit hit;hit.rank=match.suffixes.begin;
                                        probe.reason=projectFullUnique(*reference_,index_->suffixArray()[hit.rank],length,hit);
                                        if(probe.reason==FullUniqueReason::Eligible)probe.hit=hit;
                                    }
                                    if(probe.profile)probe.guard_ns+=nanos(before);
                                    const auto facts=audit.profile?Clock::now():Clock::time_point{};
                                    audit.prefix=match.length;audit.raw_begin=match.suffixes.begin;audit.raw_end=match.suffixes.end;
                                    if(probe.hit){splice.reason=SplicePairReason::OldAccept;audit.reason=AnchorUniqueReason::Whole;if(audit.profile)audit.guard_ns+=nanos(facts);return std::monostate{};}
                                    // One synchronous attempt while initial_match[0] is alive and
                                    // before store. Decline continues this exact loop and interval.
                                    if(audit.profile){audit.guard_ns+=nanos(facts);guard_before_cut=audit.guard_ns;cut=Clock::now();}audit.cut_reached=true;
                                    const auto extra=audit.profile?Clock::now():Clock::time_point{};
                                    if(out.splits.size()!=1||size!=length)audit.reason=AnchorUniqueReason::Split;
                                    else if(match.length==length)audit.reason=AnchorUniqueReason::Whole;
                                    else if(match.suffixes.end-match.suffixes.begin!=1)audit.reason=AnchorUniqueReason::Multiple;
                                    else if(match.length<32||2*match.length<length)audit.reason=AnchorUniqueReason::Short;
                                    else {
                                        AnchorUniqueHit hit;hit.prefix.rank=hit.full.rank=match.suffixes.begin;
                                        audit.reason=projectAnchorUnique(*reference_,index_->suffixArray()[hit.prefix.rank],match.length,length,hit);
                                        if(audit.reason==AnchorUniqueReason::Accepted) {
                                            for(std::uint64_t q=match.length;q<length;++q) {
                                                const auto base=genome_[hit.full.physical+q];
                                                if(base>3){audit.reason=AnchorUniqueReason::Noncanonical;break;}
                                                if(base!=static_cast<unsigned>(sequence[q])){++hit.mismatches;audit.pair.last_mismatch=q;}
                                                if(hit.mismatches>2){audit.reason=AnchorUniqueReason::TooManyMismatch;break;}
                                                if(hit.mismatches>read.budget.mismatch_limit){audit.reason=AnchorUniqueReason::MismatchBudget;break;}
                                            }
                                            audit.hit=hit;
                                            if(audit.reason==AnchorUniqueReason::Accepted&&hit.mismatches==0)
                                                return Failure{ErrorKind::Internal,Stage::Seed,read.fragment,1,"partial singleton has zero mismatches at its full locus"};
                                        }
                                    }
                                    if(audit.profile)audit.guard_ns+=nanos(extra);
                                    if(audit.reason==AnchorUniqueReason::Accepted) {
                                        const auto short_start=audit.profile?Clock::now():Clock::time_point{};
                                        audit.pair.suffix=length-1-audit.pair.last_mismatch;
                                        if(audit.pair.suffix<14)audit.reason=AnchorUniqueReason::PairShort;
                                        if(audit.profile)audit.guard_ns+=nanos(short_start);
                                        if(audit.reason==AnchorUniqueReason::Accepted){
                                            const auto reverse_start=audit.profile?Clock::now():Clock::time_point{};
                                            // Original full natural direction1 query: no store, prefix or coverage mutation.
                                            ++audit.pair.initial_queries[1];
                                            KRINON_LOOKUP_SITE(2); initial_match[1]=KRINON_NATURAL_LOOKUP(std::span(read.encoded[2]).subspan(0,length));
                                            initial_ready[1]=true;audit.pair.prefetched=true;
                                            if(audit.profile)audit.pair.reverse_lookup_ns+=nanos(reverse_start);
                                            const auto certificate_start=audit.profile?Clock::now():Clock::time_point{};
                                            const auto& reverse=initial_match[1];
                                            audit.pair.reverse_length=reverse.length;audit.pair.reverse_begin=reverse.suffixes.begin;audit.pair.reverse_end=reverse.suffixes.end;
                                            if(reverse.length!=audit.pair.suffix||reverse.suffixes.end-reverse.suffixes.begin!=1)audit.reason=AnchorUniqueReason::PairMatch;
                                            else {
                                                audit.pair.reverse_physical=index_->suffixArray()[reverse.suffixes.begin];
                                                if(!anchorPairProjection(*reference_,*audit.hit,audit.pair.reverse_physical,audit.pair.suffix))audit.reason=AnchorUniqueReason::PairProjection;
                                            }
                                            if(audit.profile)audit.guard_ns+=nanos(certificate_start);
                                        }
                                    }
                                    if(audit.reason==AnchorUniqueReason::Accepted) {
                                        audit.attempted=true;
                                        if(!audit.callback)return Failure{ErrorKind::Internal,Stage::Seed,read.fragment,1,"anchor callback missing"};
                                        const auto callback_start=audit.profile?Clock::now():Clock::time_point{};
                                        auto decision=audit.callback(audit.context,*audit.hit);
                                        if(audit.profile)audit.callback_ns+=nanos(callback_start);
                                        if(auto* failure=std::get_if<Failure>(&decision)){if(!failure->fragment)failure->fragment=read.fragment;return *failure;}
                                        audit.accepted=std::get<AnchorUniqueDecision>(decision)==AnchorUniqueDecision::Accept;
                                        if(!audit.accepted)audit.reason=AnchorUniqueReason::Postcondition;
                                        if(audit.accepted){splice.reason=SplicePairReason::OldAccept;return std::monostate{};}
                                    }
                                    // Only after the unchanged 21 attempt declined. Keep both native Match values.
                                    splice.cut_reached=true;if(audit.profile)timer.new_cut=Clock::now();
                                    auto guard=audit.profile?Clock::now():Clock::time_point{};
                                    if(match.suffixes.end-match.suffixes.begin==1)splice.prefix_physical=index_->suffixArray()[match.suffixes.begin];
                                    if(out.splits.size()!=1||size!=length)splice.reason=SplicePairReason::Split;
                                    else if(match.length==length)splice.reason=SplicePairReason::Whole;
                                    else if(match.suffixes.end-match.suffixes.begin!=1)splice.reason=SplicePairReason::Multiple;
                                    else if(match.length<14||match.length>=length)splice.reason=SplicePairReason::Short;
                                    else {
                                        FullUniqueHit firstHit;
                                        if(projectFullUnique(*reference_,index_->suffixArray()[match.suffixes.begin],match.length,firstHit)!=FullUniqueReason::Eligible)splice.reason=SplicePairReason::Projection;
                                        else {
                                            if(audit.profile)splice.guard_ns+=nanos(guard);
                                            if(!initial_ready[1]){
                                                const auto reverse_start=audit.profile?Clock::now():Clock::time_point{};
                                                ++audit.pair.initial_queries[1];
                                                KRINON_LOOKUP_SITE(2);initial_match[1]=KRINON_NATURAL_LOOKUP(std::span(read.encoded[2]).subspan(0,length));
                                                initial_ready[1]=true;splice.extra_reverse=true;
                                                if(audit.profile)splice.reverse_ns+=nanos(reverse_start);
                                            }
                                            guard=audit.profile?Clock::now():Clock::time_point{};
                                            const auto& reverse=initial_match[1];
                                            splice.reverse_length=reverse.length;splice.reverse_begin=reverse.suffixes.begin;splice.reverse_end=reverse.suffixes.end;
                                            if(reverse.suffixes.end-reverse.suffixes.begin==1)splice.reverse_physical=index_->suffixArray()[reverse.suffixes.begin];
                                            if(reverse.suffixes.end-reverse.suffixes.begin!=1||reverse.length<14||reverse.length>=length)splice.reason=SplicePairReason::ReverseMatch;
                                            else {
                                                SplicePairHit h;
                                                splice.reason=projectSplicePair(*reference_,index_->suffixArray()[match.suffixes.begin],match.length,splice.reverse_physical,reverse.length,length,splice.limits,h);
                                                if(splice.reason==SplicePairReason::Accepted){h.prefix.rank=match.suffixes.begin;h.reverse.rank=reverse.suffixes.begin;splice.hit=h;}
                                            }
                                        }
                                    }
                                    if(audit.profile)splice.guard_ns+=nanos(guard);
                                    if(splice.reason==SplicePairReason::Accepted){
                                        splice.attempted=true;
                                        if(!splice.callback)return Failure{ErrorKind::Internal,Stage::Seed,read.fragment,1,"splice callback missing"};
                                        const auto callback_start=audit.profile?Clock::now():Clock::time_point{};
                                        auto decision=splice.callback(splice.context,*splice.hit);
                                        if(audit.profile)splice.callback_ns+=nanos(callback_start);
                                        if(auto* failure=std::get_if<Failure>(&decision)){if(!failure->fragment)failure->fragment=read.fragment;return *failure;}
                                        splice.accepted=std::get<AnchorUniqueDecision>(decision)==AnchorUniqueDecision::Accept;
                                        if(!splice.accepted)splice.reason=SplicePairReason::Postcondition;
                                        if(splice.accepted&&splice.stop_on_accept)return std::monostate{};
                                    }
                                }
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

}
