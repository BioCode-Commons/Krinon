#pragma once
#include "krinon_extension.hpp"

namespace krinon::star2711b {
inline constexpr std::string_view krinon_tail_extension_id = "krinon-tail8-v1";
inline constexpr std::string_view krinon_tail_extension_file = "krinon-tail8.ext";
namespace detail {
// First noncanonical symbol sorts after every canonical completion. The same
// saturation rule is used for both the 8-base key and reconstructed old samples.
inline std::uint32_t saturatedTail(const std::uint8_t* text, std::size_t available,
                                  unsigned bases) noexcept {
    std::uint32_t value = 0;
    for (unsigned i = 0; i < bases; ++i) {
        if (i >= available || text[i] >= 4) {
            const auto remaining = 2 * (bases - i);
            return std::uint32_t((std::uint64_t(value) << remaining) | ((1ULL << remaining) - 1));
        }
        value = (value << 2) | text[i];
    }
    return value;
}
}
class KrinonTailExtension final : public IIndexExtension {
public:
    const IndexExtensionIdentity& identity() const noexcept override { return identity_; }
    const KrinonExtensionConfig& config() const noexcept { return config_; }
    KrinonKmerEntry entry(std::uint64_t code) const noexcept { return directory_[code]; }
    std::span<const std::uint8_t> lcp() const noexcept { return lcp_; }
    std::uint16_t key(std::uint64_t rank) const noexcept {
        const auto* p = keys_ + rank * 2;
        if constexpr (std::endian::native == std::endian::little) {
            std::uint16_t value; std::memcpy(&value, p, 2); return value;
        } else return std::uint16_t(p[0]) | (std::uint16_t(p[1]) << 8);
    }
    std::uint64_t suffixCount() const noexcept { return lcp_.size() - 1; }
private:
    friend class KrinonTailExtensionBackend;
    IndexExtensionIdentity identity_;
    KrinonExtensionConfig config_;
    KrinonKmerDirectory directory_;
    std::shared_ptr<const void> owner_;
    std::span<const std::uint8_t> lcp_;
    const std::uint8_t* keys_ = nullptr;
};
class KrinonTailExtensionBackend final : public IIndexExtensionBackend {
public:
    std::string_view backendId() const noexcept override { return krinon_tail_extension_id; }
    Result<IndexExtensionLease> build(const IndexExtensionRequest&, SearchIndexLease, ReferenceLease) override;
    Result<IndexExtensionLease> load(const IndexExtensionRequest&, SearchIndexLease, ReferenceLease) override;
    Status save(const IIndexExtension&, const std::filesystem::path&) override;
    // Conversion streams the old v3 file and never loads its dense samples.
    Status convert(const std::filesystem::path& legacy, const std::filesystem::path& output,
                   SearchIndexLease, ReferenceLease, unsigned threads = 1);
};
} // namespace krinon::star2711b
