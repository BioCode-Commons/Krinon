#pragma once

#include <cstdint>
#include <memory>
#include <string>

namespace krinon::star2711b {

class SuffixArrayIndex;
class GenomeReferenceData;
class KrinonSearchExtension;
struct MappedIndexFile;

// Store a byte at every eighth physical position independently of the search directory. Use 255 as
// the conservative bound for gaps and LCPs of 255 or more.
class SparseUniqueness {
public:
    static constexpr unsigned stride = 8;
    static constexpr const char* filename = "krinon-sparse.ext";
    static std::uint64_t bytes(std::uint64_t physical) noexcept {
        return (physical + stride - 1) / stride;
    }
    static std::string header(const std::string& core, const std::string& reference,
                              std::uint64_t physical, std::uint64_t ranks) {
        return "KRUQ-1:8:" + core + ":" + reference + ":" +
               std::to_string(physical) + ":" + std::to_string(ranks) + "\n";
    }

    void load(const SuffixArrayIndex&, const GenomeReferenceData&, const KrinonSearchExtension&);

    // The caller knows the whole canonical substring occurs here. A second
    // occurrence would yield a distinct suffix starting at the same offset d
    // in its copy. All canonical starts (including synthetic ones) are ranked.
    bool unique(std::uint64_t position, std::uint64_t length) const noexcept {
        const auto d = -position & (stride - 1);
        return bounds_ && length <= 255 && d < length &&
               bounds_[(position + d) / stride] < length - d;
    }
private:
    std::shared_ptr<MappedIndexFile> owner_;
    const std::uint8_t* bounds_ = nullptr;
};

} // namespace krinon::star2711b
