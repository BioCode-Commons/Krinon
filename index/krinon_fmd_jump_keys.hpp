#pragma once
#include "krinon_extension.hpp"
#include <functional>
namespace krinon::star2711b {
inline constexpr std::string_view krinon_fmd_jump_keys_id="krinon-fmd-jump-keys-v1";
// Owns only the little-endian uint16 tail keys. No directory, LCP or file mapping.
class KrinonFmdJumpKeys final : public IIndexExtension {
public:
    const IndexExtensionIdentity& identity() const noexcept override { return identity_; }
    unsigned k() const noexcept { return k_; }
    std::uint64_t size() const noexcept { return count_; }
    std::span<const std::uint8_t> bytes() const noexcept { return {keys_.get(),count_*2}; }
    static Result<std::shared_ptr<const KrinonFmdJumpKeys>> load(const std::filesystem::path&,
        SearchIndexLease,ReferenceLease,unsigned expected_k,std::function<void()> before_publish={});
private:
    IndexExtensionIdentity identity_;
    unsigned k_=0;
    std::uint64_t count_=0;
    std::unique_ptr<std::uint8_t[]> keys_;
};
}
