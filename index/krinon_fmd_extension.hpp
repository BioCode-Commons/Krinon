#pragma once
#include "krinon_extension.hpp"
#include <array>
#include <bit>
#include <functional>

namespace krinon::star2711b {
inline constexpr std::string_view krinon_fmd_extension_id="krinon-filtered-fmd-v1";
inline constexpr std::string_view krinon_fmd_extension_file="krinon-fmd.ext";
struct alignas(64) FmdBlock { std::uint64_t checkpoint[4], plane[4]; };
static_assert(sizeof(FmdBlock)==64);
struct FmdBiInterval { std::uint64_t forward=0,reverse=0,count=0; };
struct FmdRankPair { std::array<std::uint64_t,4> lower{},upper{}; };
namespace detail {
inline std::uint64_t fmdMask(unsigned offset) noexcept { return offset ? (1ULL<<offset)-1 : 0; }
inline unsigned fmdPortablePopcount(std::uint64_t x) noexcept {
    x-= (x>>1)&0x5555555555555555ULL;
    x=(x&0x3333333333333333ULL)+((x>>2)&0x3333333333333333ULL);
    x=(x+(x>>4))&0x0f0f0f0f0f0f0f0fULL;
    return (x*0x0101010101010101ULL)>>56;
}
// The kernel is chosen once per search, never through a per-rank function pointer.
inline FmdRankPair fmdRankPortable(const FmdBlock* blocks,std::uint64_t lo,std::uint64_t hi) noexcept {
    FmdRankPair out;const auto& a=blocks[lo/64];const auto& b=blocks[hi/64];
    const auto lm=fmdMask(lo%64),hm=fmdMask(hi%64);
    if(lo/64==hi/64)for(unsigned c=0;c<4;++c){const auto bits=a.plane[c],base=a.checkpoint[c];
        out.lower[c]=base+fmdPortablePopcount(bits&lm);out.upper[c]=base+fmdPortablePopcount(bits&hm);}
    else for(unsigned c=0;c<4;++c){out.lower[c]=a.checkpoint[c]+fmdPortablePopcount(a.plane[c]&lm);
        out.upper[c]=b.checkpoint[c]+fmdPortablePopcount(b.plane[c]&hm);}
    return out;
}
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("popcnt"),always_inline)) inline FmdRankPair fmdRankPopcnt(
    const FmdBlock* blocks,std::uint64_t lo,std::uint64_t hi) noexcept {
    FmdRankPair out;const auto& a=blocks[lo/64];const auto& b=blocks[hi/64];
    const auto lm=fmdMask(lo%64),hm=fmdMask(hi%64);
    if(lo/64==hi/64)for(unsigned c=0;c<4;++c){const auto bits=a.plane[c],base=a.checkpoint[c];
        out.lower[c]=base+__builtin_popcountll(bits&lm);out.upper[c]=base+__builtin_popcountll(bits&hm);}
    else for(unsigned c=0;c<4;++c){out.lower[c]=a.checkpoint[c]+__builtin_popcountll(a.plane[c]&lm);
        out.upper[c]=b.checkpoint[c]+__builtin_popcountll(b.plane[c]&hm);}
    return out;
}
#endif
bool fmdHasPopcnt() noexcept;
}
class KrinonFmdExtension final : public IIndexExtension {
public:
    const IndexExtensionIdentity& identity() const noexcept override {return identity_;}
    const KrinonExtensionConfig& config() const noexcept {return config_;}
    KrinonKmerEntry entry(std::uint64_t code) const noexcept {return directory_[code];}
    std::uint64_t suffixCount() const noexcept {return count_;}
    std::uint64_t c(unsigned base) const noexcept {return cumulative_[base];}
    const FmdBlock* blocks() const noexcept {return blocks_;}
    FmdBiInterval single(unsigned base) const noexcept {
        return {c(base),c(base^3),c(base+1)-c(base)};
    }
    FmdBiInterval extendPortable(FmdBiInterval bi,unsigned base) const noexcept;
    FmdBiInterval extendPopcnt(FmdBiInterval bi,unsigned base) const noexcept;
private:
    friend class KrinonFmdExtensionBackend;
    IndexExtensionIdentity identity_;
    KrinonExtensionConfig config_;
    KrinonKmerDirectory directory_;
    std::shared_ptr<const void> owner_;
    std::uint64_t count_=0;
    std::array<std::uint64_t,5> cumulative_{};
    const FmdBlock* blocks_=nullptr;
};
class KrinonFmdExtensionBackend final : public IIndexExtensionBackend {
public:
    std::string_view backendId() const noexcept override {return krinon_fmd_extension_id;}
    Result<IndexExtensionLease> build(const IndexExtensionRequest&,SearchIndexLease,ReferenceLease) override;
    Result<IndexExtensionLease> load(const IndexExtensionRequest&,SearchIndexLease,ReferenceLease) override;
    Status save(const IIndexExtension&,const std::filesystem::path&) override;
    Status convert(const std::filesystem::path&,const std::filesystem::path&,SearchIndexLease,ReferenceLease,unsigned threads=1, std::function<void()> verify_inputs={});
};
} // namespace krinon::star2711b
