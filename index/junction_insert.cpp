#include "junction_insert.hpp"
#include "wide_suffix_array.hpp"
#include "../reference/genome.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace krinon::star2711b::detail {
namespace {

using U64 = std::uint64_t;
using U32 = std::uint32_t;
using Byte = std::uint8_t;
constexpr Byte padding = static_cast<Byte>(BaseCode::GenomePadding);

// A suffix position in the compact text names a base in either the forward
// or reverse strand of a novel junction. Move old and new positions into
// the four-segment physical layout used by the seed finder.
struct Remap {
    U64 start, old_size, new_size, stride, real, extra;
    std::vector<U32> old_ids, added_ids;
    Remap(const GenomeReferenceData& old, const GenomeReferenceData& next)
        : start(2*old.storage().forward.size()+40), old_size(old.synthetic().size()),
          new_size(next.synthetic().size()), stride(2*next.sjdbOverhang()+1),
          real(old.storage().forward.size()),extra(next.storage().forward.size()-real) {
        if (old_size && old.sjdbOverhang()!=next.sjdbOverhang())
            throw std::invalid_argument("cannot change existing junction overhang");
        if (2*(new_size+extra)+2>UINT32_MAX)
            throw std::length_error("inserted sequence exceeds 32-bit offsets");
        auto previous=old.junctions();
        for (const auto& j : next.junctions()) {
            const auto id = j.id.value;
            if (!previous.empty() && previous.front().lookup_intron.begin.value == j.lookup_intron.begin.value &&
                previous.front().lookup_intron.end.value == j.lookup_intron.end.value) {
                if (j.donor_sequence_begin.value!=previous.front().donor_sequence_begin.value ||
                    j.acceptor_sequence_begin.value!=previous.front().acceptor_sequence_begin.value)
                    throw std::invalid_argument("replacement of an indexed junction sequence");
                old_ids.push_back(id);
                previous=previous.subspan(1);
            } else added_ids.push_back(id);
        }
        if (!previous.empty()) throw std::invalid_argument("junction insertion cannot remove old junctions");
    }
    U64 remapOld(U64 p) const {
        // Forward coordinates are stable. A longer forward sequence moves
        // the old reverse complement and both annotated segments.
        if (p<start) return p+(p>=real ? 2*extra : 0);
        const bool reverse=p>=start+old_size+20;
        const auto offset=reverse ? start+2*old_size+19-p : p-start;
        const U64 mapped=old_ids[offset/stride]*stride+offset%stride;
        return start+2*extra+(reverse ? 2*new_size+19-mapped : mapped);
    }
    U32 remapNew(U64 p) const {
        const auto size=added_ids.size()*stride;
        if (p>2*size) return 2*new_size+p-2*size-1;
        const bool reverse=p>=size;
        const auto offset=reverse ? size*2-1-p : p;
        const auto mapped=added_ids[offset/stride]*stride+offset%stride;
        return reverse ? 2*new_size-1-mapped : mapped;
    }
    U64 physical(U32 p) const {
        if (p>=2*new_size) {
            const U64 x=p-2*new_size;
            return real+x+(x>=extra ? 20 : 0);
        }
        return start+2*extra+p+(p>=new_size ? 20 : 0);
    }
};

// SA-IS uses zero for its sentinel. Shift the alphabet by one, then undo
// that shift before binary searches in the base index.
std::vector<Byte> newText(const Remap& ids, const GenomeReferenceData& next) {
    std::vector<Byte> text(2*ids.added_ids.size()*ids.stride);
    std::size_t i=0;
    for (auto id : ids.added_ids) {
        for (auto base : next.synthetic().subspan(id*ids.stride,ids.stride)) {
            const Byte v=static_cast<Byte>(base);
            text[i]=v+1;
            text[text.size()-1-i]=(v<4 ? 3-v : v)+1;
            ++i;
        }
    }
    text.push_back(padding+1); // terminate the last reverse-strand suffix
    if (ids.extra) {
        const auto offset=text.size();
        text.resize(offset+2*ids.extra+1,padding+1);
        for (U64 i=0;i<ids.extra;++i) {
            const Byte v=Byte(next.storage().forward[ids.real+i]);
            text[offset+i]=v+1;
            text[offset+2*ids.extra-1-i]=(v<4 ? 3-v : v)+1;
        }
    }
    return text;
}

std::vector<U32> orderNew(std::vector<Byte>& text, U64 referenceStart, unsigned threads) {
    auto sorted=buildSuffixArraySais64(text,threads);
    for (auto& v : text) --v;
    // STAR inserts chromosomes before junctions. Retain the full suffix
    // order for appended chromosomes and use position to break junction ties.
    const U64 reverseStart=referenceStart+(text.size()-referenceStart)/2;
    const auto resolve=[referenceStart,reverseStart](auto first,auto last) {
        if (referenceStart!=reverseStart) {
            auto sj=std::stable_partition(first,last,[referenceStart](U32 p){return p>=referenceStart;});
            std::stable_partition(first,sj,[reverseStart](U32 p){return p<reverseStart;});
            first=sj;
        }
        std::sort(first,last);
    };
    // SA-IS puts the sentinel first and all non-canonical starts last.
    auto end=sorted.size();
    while (end>1 && text[sorted[end-1]]>=4) --end;
    std::vector<U32> order(sorted.begin()+1,sorted.begin()+end);
    sorted={}; sorted.shrink_to_fit();
#ifdef KRINON_KEEP_SERIAL_JUNCTION_TIES
    for (std::size_t first=0; first<order.size();) {
        auto last=first+1;
        while (last<order.size()) {
            const auto a=order[first], b=order[last];
            std::size_t k=0;
            while (text[a+k]==text[b+k] && text[a+k]!=padding) ++k;
            if (text[a+k]!=text[b+k]) break;
            ++last;
        }
        if (last>first+1) resolve(order.begin()+first,order.begin()+last);
        first=last;
    }
#else
    // Sorting complete suffixes can interleave otherwise identical junctions.
    // Compare only suffixes of identical length up to the nearest spacer.
    // Mark every boundary before sorting disjoint runs, including those that
    // cross worker partitions. Lengths are independent of suffix-array rank.
    std::vector<U32> length(text.size());
    for (std::size_t p=text.size()-1;p>0;--p)
        if (text[p-1]!=padding) length[p-1]=length[p]+1;
    std::vector<Byte> same(order.size()+1);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static)
#endif
    for (std::int64_t i=1;i<std::int64_t(order.size());++i) {
        const auto a=order[i-1], b=order[i];
        same[i]=length[a]==length[b] && std::memcmp(text.data()+a,text.data()+b,length[a])==0;
    }
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(dynamic,65536)
#endif
    for (std::int64_t i=0;i<std::int64_t(order.size());++i) {
        if (same[i] || !same[i+1]) continue;
        auto last=i+2;
        while (same[last]) ++last;
        resolve(order.begin()+i,order.begin()+last);
    }
#endif
    return order;
}

struct Prefix {
    U32 bits;
    unsigned valid;
    Prefix(const Byte* p, unsigned depth) : bits(0), valid(0) {
        for (; valid<depth && p[valid]<4; ++valid) bits=(bits<<2)|p[valid];
        // Short prefixes containing N or a boundary follow every valid
        // continuation. Attach them to the last possible continuation.
        const auto shift=2*(depth-valid);
        bits=(bits<<shift) | ((1u<<shift)-1);
    }
};

struct BaseSearch {
    const PackedSuffixArray& sa;
    const StarPrefixIndex& directory;
    unsigned depth;
    std::span<const BaseCode> genome;
    U64 real, sj;
    const Byte* referenceStart;
    const Byte* reverseStart;
    U64 comparisonLimit;
    bool greater(const Byte* query, U64 pos, unsigned skip) const {
        const bool reverse=(pos>=real && pos<2*real+20) || pos>=2*real+sj+60;
        const U64 offset=pos<real ? pos : pos<2*real+20 ? 2*real+19-pos :
            pos<2*real+sj+60 ? pos-real-40 : 3*real+2*sj+59-pos;
        for (U64 i=skip;i<comparisonLimit;++i) {
            auto base = (reverse ? i>offset : offset+i>=genome.size()) ?
                padding : Byte(genome[reverse ? offset-i : offset+i]);
            if (reverse && base<4) base=3-base;
            if (base!=query[i]) return base>query[i];
            if (base==padding) {
                // New junctions follow existing suffixes. New chromosomes
                // sit between the original genome and annotated junctions
                // in forward order, and in the opposite order on the RC.
                if (query<referenceStart) return false;
                if (query<reverseStart) return pos>=real;
                return reverse && pos<2*real+20;
            }
        }
        return false; // equal through the indexed suffix length
    }
    U64 upper(const Byte* query, Prefix code) const {
        U64 lo=0, hi=sa.size();
        unsigned matched=0;
        for (auto n=code.valid; n; --n) {
            const U64 i=directory.levelStart(n)+(code.bits>>(2*(depth-n)));
            const auto entry=directory[i];
            if (entry&directory.absentMask()) continue;
            lo=entry&directory.rankMask();
            if (i+1<directory.levelEnd(n)) hi=directory[i+1]&directory.rankMask();
            // N tails may follow a valid bucket, so even inside a bucket
            // recheck the whole string if the next entry could skip a gap.
            if (!(entry&directory.nMask()) && i+1<directory.levelEnd(n) &&
                !(directory[i+1]&directory.absentMask())) matched=n;
            break;
        }
        while (lo<hi) {
            const auto mid=lo+(hi-lo)/2;
            if (greater(query,sa[mid],matched)) hi=mid;
            else lo=mid+1;
        }
        return lo;
    }
};

// Every level of the prefix directory is an ordered merge. Count the new
// suffixes preceding each old interval. Gaps point to the next present
// prefix. N marks from the original genome are retained.
StarPrefixIndex mergePrefixes(const BaseSearch& old, U64 genome_size,
        std::span<const Prefix> codes, std::span<const U64> ranks) {
    const auto& dir=old.directory;
    const auto depth=old.depth;
    const auto width=StarPrefixIndex::width(genome_size);
    const U64 nbit=U64(1)<<(width-2), absent=nbit<<1;
    auto table=PackedSuffixArray::zeroed(StarPrefixIndex::entryCount(depth),width);
    for (unsigned level=1;level<=depth;++level) {
        const auto start=dir.levelStart(level), end=dir.levelEnd(level);
        const auto shift=2*(depth-level);
        U64 j=codes.size(), next=old.sa.size()+codes.size();
        bool mark=false;
        for (U64 i=end;i>start;) {
            --i;
            const auto old_entry=dir[i];
            const bool present=!(old_entry&dir.absentMask());
            const auto after=j;
            while (j && (codes[j-1].bits>>shift)==i-start) --j;
            const bool added=after>j && codes[j].valid>=level;
            mark |= after>j && codes[after-1].valid<level;
            if (present || added) {
                next=(present ? old_entry&dir.rankMask() : ranks[j])+j;
                table.set(i,next|((mark || (old_entry&dir.nMask())) ? nbit : 0));
                mark=false;
            } else table.set(i,next|absent);
        }
    }
    return StarPrefixIndex::fromPacked(depth,genome_size,std::move(table));
}

struct Insertions {
    std::vector<U64> bits;
    std::vector<U32> previous;
    static constexpr U64 block = 1<<17; // multiple of eight for byte-aligned output
    Insertions(U64 size,std::span<const U64> ranks)
        : bits((size+63)/64),previous((size+block-1)/block) {
        for (U64 j=0; j<ranks.size(); ++j) {
            const auto merged=ranks[j]+j;
            bits[merged/64]|=U64(1)<<(merged%64);
        }
        U64 count=0;
        for (U64 first=0;first<size;first+=block) {
            previous[first/block]=count;
            for (auto i=first/64;i<std::min<U64>(bits.size(),(first+block)/64);++i)
                count+=std::popcount(bits[i]);
        }
        if (count!=ranks.size()) throw std::logic_error("inconsistent junction insertion ranks");
    }
};

PackedSuffixArray mergePositions(const Remap& ids, const PackedSuffixArray& base, U64 physical,
        std::span<const U32> added, const Insertions& merge, unsigned threads) {
    const auto width=PackedSuffixArray::widthFor(physical);
    const auto count=base.size()+added.size();
    const auto bytes=PackedSuffixArray::requiredBytes(count,width)+7;
    auto data=std::make_shared_for_overwrite<Byte[]>(bytes);
    std::fill_n(data.get()+bytes-7,7,Byte{});
    // Each worker exclusively owns complete packed bytes. Writing with an
    // accumulator avoids read/modify/write races at the block boundaries.
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static)
#endif
    for (std::int64_t block=0;block<std::int64_t(merge.previous.size());++block) {
        const U64 first=block*Insertions::block;
        U64 j=merge.previous[block], old=first-j;
        auto* ptr=data.get()+first/8*width;
        U64 buffer=0;
        unsigned filled=0;
        for (auto i=first;i<std::min(count,first+Insertions::block);++i) {
            const auto p=(merge.bits[i/64]>>(i%64))&1 ?
                ids.physical(added[j++]) : ids.remapOld(base[old++]);
            buffer|=p<<filled;
            filled+=width;
            if (filled>=64) {
                if constexpr (std::endian::native==std::endian::little) std::memcpy(ptr,&buffer,8);
                else for (unsigned k=0;k<8;++k) ptr[k]=Byte(buffer>>(8*k));
                ptr+=8;
                filled-=64;
                buffer=filled ? p>>(width-filled) : 0;
            }
        }
        for (unsigned i=0;i<filled;i+=8) *ptr++=Byte(buffer>>i);
    }
    return PackedSuffixArray::fromView(width,count,{data.get(),bytes},data);
}

} // namespace

SearchIndexLease insertJunctions(const SuffixArrayIndex& index, const GenomeReferenceData& old,
        std::shared_ptr<const GenomeReferenceData> next, IndexGeneration generation, unsigned threads) {
    if (old.storage().forward.size()>next->storage().forward.size() ||
        !std::equal(old.storage().forward.begin(),old.storage().forward.end(),next->storage().forward.begin()))
        throw std::invalid_argument("index extension must preserve existing chromosome sequences");
    if (index.prefixIndex().bytes().empty())
        throw std::invalid_argument("junction insertion requires the base prefix table");
    const Remap ids(old,*next);
    const U64 real=ids.real, total=real+ids.extra+ids.new_size, physical=2*total+80;
    auto text=newText(ids,*next);
    const auto firstReference=2*ids.added_ids.size()*ids.stride+1;
    const BaseSearch base{index.suffixArray(),index.prefixIndex(),index.prefixBases(),
                          old.starGenome(),real,ids.old_size,text.data()+firstReference,
                          text.data()+firstReference+ids.extra,index.suffixLengthMax()};
    auto order=orderNew(text,firstReference,threads);
    std::vector<Prefix> codes;
    codes.reserve(order.size());
    for (auto p : order) codes.emplace_back(text.data()+p,base.depth);
    std::vector<U64> ranks(order.size());
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(dynamic,2048)
#endif
    for (std::int64_t i=0;i<std::int64_t(order.size());++i) {
        ranks[i]=base.upper(text.data()+order[i],codes[i]);
        order[i]=ids.remapNew(order[i]);
    }
    if (!std::is_sorted(ranks.begin(),ranks.end()))
        throw std::logic_error("non-monotonic insertion ranks in base suffix array");
    text={}; text.shrink_to_fit();
    auto prefix=mergePrefixes(base,total,codes,ranks);
    codes={}; codes.shrink_to_fit();
    Insertions insert(base.sa.size()+order.size(),ranks);
    ranks={}; ranks.shrink_to_fit();
    auto sa=mergePositions(ids,base.sa,physical,order,insert,threads);
    auto identity=index.identity();
    identity.reference_semantic_id=next->semanticId();
    identity.artifact_sha256.clear();
    identity.generation=generation;
    return std::make_shared<const SuffixArrayIndex>(std::move(identity),next,std::filesystem::path{},
        std::string(index.algorithmId()),index.prefixBases(),index.suffixLengthMax(),physical,
        std::move(sa),std::vector<PrefixRange>{},std::move(prefix));
}

} // namespace krinon::star2711b::detail
