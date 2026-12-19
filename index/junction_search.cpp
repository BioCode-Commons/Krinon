#include "junction_search.hpp"
#include "physical_sequence.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <stdexcept>

namespace krinon::star2711b {
namespace {
using Byte=std::uint8_t;

// At most 255 canonical bases. Every physical strand has twenty padding
// bytes, so even the last load fits when a suffix ends at a boundary.
unsigned commonPrefix(const Byte* a,const Byte* b) {
    unsigned n=0;
    if constexpr (std::endian::native==std::endian::little) {
        for (;n<248;n+=8) {
            std::uint64_t x,y;
            std::memcpy(&x,a+n,8);
            std::memcpy(&y,b+n,8);
            const auto stop=(x^y)|(x&0xfcfcfcfcfcfcfcfcULL);
            if (stop) return n+std::countr_zero(stop)/8;
        }
    }
    while (n<255 && a[n]<4 && a[n]==b[n]) ++n;
    return n;
}

std::uint32_t sampleKey(const Byte* p) {
    std::uint32_t result=0;
    for (unsigned i=0;i<16;++i) {
        if (p[i]>=4) {
            const auto n=2*(16-i);
            return std::uint32_t((std::uint64_t(result)<<n)|((std::uint64_t(1)<<n)-1));
        }
        result=(result<<2)|p[i];
    }
    return result;
}

KrinonKmerEntry entry(const StarPrefixIndex& dir,unsigned k,std::uint64_t code,const Byte* lcp,std::uint64_t count) {
    const std::uint64_t i=dir.levelStart(k)+code;
    auto item=dir[i];
    if (item&dir.absentMask()) {
        // Empty k-mers point to the longest populated parent. This includes
        // matches that terminate at N or at a chromosome/junction boundary.
        while (--k) {
            code>>=2;
            item=dir[dir.levelStart(k)+code];
            if (!(item&dir.absentMask())) return {item&dir.rankMask(),0,k};
        }
        return {};
    }
    const std::uint64_t begin=item&dir.rankMask();
    std::uint64_t end=i+1==dir.levelEnd(k) ? count : dir[i+1]&dir.rankMask();
    // Partial suffixes can be sorted between adjacent canonical k-mers.
    // None of these share the full k bases with their predecessor.
    while (end>begin+1 && lcp[end-1]<k) --end;
    return {begin,end-begin,k};
}

} // namespace

SearchIndexBundle JunctionSearchTables::build(SearchIndexLease core,ReferenceLease reference,unsigned threads) {
    const auto& index=static_cast<const SuffixArrayIndex&>(*core);
    const auto& genome=static_cast<const GenomeReferenceData&>(*reference);
    const auto& sa=index.suffixArray();
    const auto& dir=index.prefixIndex();
    if (index.identity().reference_semantic_id!=reference->view().semantic_id ||
        !index.prefixBases() || dir.bytes().empty())
        throw std::invalid_argument("runtime search requires the updated reference and prefix table");

    auto out=std::make_shared<KrinonSearchExtension>();
    out->identity_={std::string(krinon_search_extension_id),"runtime-junctions",1,
                    {},core->identity().artifact_sha256,core->identity().reference_semantic_id,{}};
    const auto k=std::min(14u,index.prefixBases());
    // Each extra rank sample at depth 14 costs 4^14 * 4 bytes (1 GiB).
    // Four probes leave space for the enlarged suffix array and Solo.
    // The ordinary exact interval search still resolves each probe gap.
    const unsigned samples=k==14 ? 4 : 16;
    out->config_={k,samples};
    const auto n=sa.size();
    auto lengths=std::make_shared_for_overwrite<Byte[]>(n+1);
    lengths[0]=lengths[n]=0;
    const auto text=makeStarPhysicalSequence(genome,0);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static)
#endif
    for (std::int64_t first=1;first<std::int64_t(n);first+=65536) {
        const auto end=std::min<std::uint64_t>(n,first+65536);
        auto prev=text.data()+sa[first-1];
        for (std::uint64_t rank=first;rank<end;++rank) {
            if (rank+32<end) __builtin_prefetch(text.data()+sa[rank+32],0,0);
            auto p=text.data()+sa[rank];
            lengths[rank]=commonPrefix(prev,p);
            prev=p;
        }
    }
    out->lcp_owner_=lengths;
    out->lcp_={lengths.get(),n+1};

    const auto ranks=std::max(1u,unsigned(std::bit_width(n)));
    const auto buckets=std::uint64_t(1)<<(2*k);
    // An adjacent prefix rank bounds the canonical bucket size even
    // when the range also contains short suffixes ending in padding.
    std::uint64_t largest=1;
    const auto start=dir.levelStart(k);
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(max:largest)
#endif
    for (std::int64_t code=0;code<std::int64_t(buckets);++code) {
        const auto first=dir[start+code]&dir.rankMask();
        const auto next=code+1==std::int64_t(buckets) ? n : dir[start+code+1]&dir.rankMask();
        largest=std::max(largest,next-first);
    }
    auto directory=KrinonKmerDirectory::zeroed(buckets,ranks,std::bit_width(largest));
    const auto bytes=buckets*samples*4;
    auto keys=std::make_shared_for_overwrite<Byte[]>(bytes+7);
    std::fill_n(keys.get()+bytes,7,Byte{});
#ifdef _OPENMP
    #pragma omp parallel for num_threads(threads) schedule(dynamic,8192)
#endif
    for (std::int64_t code=0;code<std::int64_t(buckets);++code) {
        const auto range=entry(dir,k,code,lengths.get(),n);
        directory.set(code,range);
        auto* target=keys.get()+code*samples*4;
        if (range.count<=samples) {
            std::fill_n(target,samples*4,Byte{});
            continue;
        }
        for (unsigned j=0;j<samples;++j) {
            const auto pos=sa[range.begin+j*range.count/samples];
            const auto value=sampleKey(text.data()+pos+k);
            for (unsigned i=0;i<4;++i) target[4*j+i]=Byte(value>>(8*i));
        }
    }
    out->directory_=std::move(directory);
    out->samples_=PackedSuffixArray::fromView(32,buckets*samples,{keys.get(),bytes+7},keys);
    return {std::move(core),std::move(reference),{std::move(out)}};
}

} // namespace krinon::star2711b
