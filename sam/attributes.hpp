#pragma once

#include "config.hpp"
#include "model.hpp"
#include "../reference/view.hpp"

#include <unordered_map>

namespace krinon::star2711b {

struct SamAttributes {
    std::vector<std::string> tags{"NH","HI","AS","nM"};
    std::uint32_t hi_start=1,unique_mapq=255,flag_and=65535,flag_or=0;
    std::uint64_t max_hits=UINT64_MAX;
    std::string vcf;
    bool wasp=false;
    std::string separators="/";
    std::vector<std::string> input_tags{"All"};
    bool input_alignment=false;
    enum class ReferenceFilter { None, Only, Any };
    ReferenceFilter filter=ReferenceFilter::None;
    std::size_t first_added=0;
    bool bam=false, number=false, strand=false, fastx=false, custom=false, manifest=false;
    std::vector<std::string> groups,group_ids,comments;
    std::string hd,pg;
    void header(SamConfig&) const;
};

// STAR jM values use 20 + motif for an annotated intron.
unsigned intronCode(ReferenceView, std::uint64_t begin, std::uint64_t end,
                    const SjdbEntry** entry=nullptr);

class AttributeWriter {
public:
    AttributeWriter(const SamAttributes&,ReferenceView);
    void apply(FragmentId,std::vector<SamRecord>&) const;
private:
    void filterReferences(std::vector<SamRecord>&) const;
    const SamAttributes& settings_;
    ReferenceView ref_;
    std::unordered_map<std::string_view,std::uint64_t> starts_;
    bool distance_=false, junctions_=false, blocks_=false, mate_cigar_=false;
};

} // namespace krinon::star2711b
