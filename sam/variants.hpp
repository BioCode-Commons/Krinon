#pragma once

#include "model.hpp"
#include "../reference/view.hpp"

#include <filesystem>
#include <span>
#include <unordered_map>

namespace krinon::star2711b {

struct VariantHit {
    std::uint32_t position,offset;
    MateId mate;
    unsigned allele;
    std::array<char,2> bases;
};

// A coordinate-sorted SNV index per chromosome. Each bin stores the first
// position at or beyond its boundary, including a sentinel for the last bin.
class VariantIndex {
public:
    VariantIndex(const std::filesystem::path&,const ReferenceMetadata&,bool heterozygous_only);
    void overlaps(const SamRecord&,std::vector<VariantHit>&) const;
    static void annotate(std::span<SamRecord>,std::span<const VariantHit>);
private:
    static constexpr unsigned shift=14;
    struct Site { std::uint32_t position; std::array<char,2> bases; };
    struct ChromosomeSites {
        std::uint64_t length;
        std::vector<Site> sites;
        std::vector<std::size_t> bins;
    };
    std::unordered_map<std::string,ChromosomeSites> index_;
};

} // namespace krinon::star2711b
