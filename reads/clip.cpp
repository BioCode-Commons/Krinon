#include "clip.hpp"

#include <algorithm>
#include <bit>

namespace krinon::star2711b {
namespace {

constexpr auto alphabet=[] {
    std::array<unsigned char,256> codes{};
    codes.fill(4);
    for (unsigned i=0;i<4;++i) codes["ACGT"[i]]=codes["acgt"[i]]=i;
    return codes;
}();
unsigned base(char c) { return alphabet[static_cast<unsigned char>(c)]; }

std::size_t polyA(std::string_view read) {
    if (read.size()<20) return 0;
    std::size_t best=0;
    int score=0;
    for (std::size_t length=1;length<=read.size();++length) {
        if (!base(read[read.size()-length])) {
            ++score;
            if (score*10>=int(length)*7) best=score>=20 ? length : 0;
        } else {
            score-=2;
            if (int(length)-score>27) break;
        }
    }
    return best;
}

// Overlap mode. A length-one gap and every additional gap base cost two.
// Free first row and column, best score on the last row or last column.
// STAR's CR4 query is compared against 91 read bases padded with N.
std::size_t templateSwitch(std::string_view read,std::string_view adapter) {
    if (adapter.size()<20 || read.size()<20) return 0;
    std::array<int,92> dp{};
    std::array<unsigned,92> target{};
    for (unsigned j=1;j<=91;++j) target[j]=j<=read.size() ? base(read[j-1]) : 4;
    int last=0;
    for (char c : adapter) {
        const auto query=base(c);
        int diagonal=0;
        for (unsigned j=1;j<=91;++j) {
            const auto above=dp[j];
            const int score=target[j]==query ? int(query<4) : -2;
            dp[j]=std::max(diagonal+score,std::max(dp[j-1],above)-2);
            diagonal=above;
        }
        last=std::max(last,dp[91]);
    }
    const auto best=std::max_element(dp.begin()+1,dp.end());
    const auto length=last>*best ? 91 : int(best-dp.begin());
    const auto score=std::max(last,*best);
    if (score<20 || (score==20 && length>26) || (score==21 && length>30)) return 0;
    return length;
}

} // namespace

void MateClipping::compile() {
    low=high=invalid=mask=0;
    const auto& adapter=ends[1].adapter;
    if (adapter=="polyA" || adapter.size()>64) return;
    for (auto it=adapter.rbegin();it!=adapter.rend();++it) {
        const auto b=base(*it);
        low=(low<<1)|(b&1);
        high=(high<<1)|((b>>1)&1);
        invalid=(invalid<<1)|(b==4);
        mask=(mask<<1)|1;
    }
}

std::size_t MateClipping::adapter3(std::string_view read) const {
    const auto& adapter=ends[1].adapter;
    if (adapter.empty()) return 0;
    const double limit=ends[1].adapter_mismatch_fraction;
    unsigned matches=0,errors=0;
    std::size_t clipped=0;
    // Scan backwards so the earliest position wins an exact tie. N in
    // a read contributes neither a match nor a mismatch to STAR localSearch.
    const auto consider=[&](std::size_t i,unsigned m,unsigned e) {
        if (m && (m>matches || (m==matches && e<=errors)) && double(e)/m<=limit) {
            matches=m;
            errors=e;
            clipped=read.size()-i;
        }
    };
    if (adapter=="polyA") {
        unsigned m=0,e=0;
        for (auto i=read.size();i--;) {
            const auto x=base(read[i]);
            if (x<4) x ? ++e : ++m;
            consider(i,m,e);
        }
        return clipped;
    }
#ifndef KRINON_SCALAR_ADAPTER
    if (adapter.size()<=64) {
        // Two bit planes hold up to 64 bases. Extend the window by one
        // base per step and count all differences in a single word.
        std::uint64_t a=0,b=0,valid=0;
        for (auto i=read.size();i--;) {
            const auto x=base(read[i]);
            a=(a<<1)|(x&1);
            b=(b<<1)|((x>>1)&1);
            valid=((valid<<1)|(x!=4))&mask;
            const auto e=std::popcount(((a^low)|(b^high)|invalid)&valid);
            consider(i,std::popcount(valid)-e,e);
        }
        return clipped;
    }
#endif
    for (auto i=read.size();i--;) {
        unsigned m=0,e=0;
        for (std::size_t j=0;j<std::min(adapter.size(),read.size()-i);++j) {
            const auto x=base(read[i+j]);
            if (x<4) x==base(adapter[j]) ? ++m : ++e;
        }
        consider(i,m,e);
    }
    return clipped;
}

ClipState MateClipping::trim(std::string_view read) const {
    ClipState out{};
    const auto take=[&](std::size_t n,bool left) {
        n=std::min(n,read.size());
        if (left) read.remove_prefix(n);
        else read.remove_suffix(n);
        return n;
    };
    const auto prefix=cell_ranger ? templateSwitch(read,ends[0].adapter) : 0;
    out.fixed_5p=take(ends[0].fixed_bases,true);
    out.adapter_5p=take(prefix,true);
    out.after_adapter_5p=take(ends[0].bases_after_adapter,true);
    out.fixed_3p=take(ends[1].fixed_bases,false);
    out.adapter_3p=take(cell_ranger ? polyA(read) : adapter3(read),false);
    out.after_adapter_3p=take(ends[1].bases_after_adapter,false);
    out.total_5p=out.fixed_5p+out.adapter_5p+out.after_adapter_5p;
    out.total_3p=out.fixed_3p+out.adapter_3p+out.after_adapter_3p;
    return out;
}

} // namespace krinon::star2711b
