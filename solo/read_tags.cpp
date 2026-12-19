#include "read_tags.hpp"

#include <algorithm>

namespace krinon::star2711b::solo {
namespace {

int statusCode(Match m) {
    switch (m.status) {
    case NoAdapter: return -21;
    case NoUmi: return -22;
    case NoCb: return -11;
    case TooManyMismatch: return -12;
    case Exact: return 0;
    case Single: return 1;
    case Multiple: return m.matches;
    case Ncb: return -2;
    case TooManyMatches: return -3;
    case Numi: return -23;
    case Homopolymer: return -24;
    default: return -1;
    }
}

std::string slice(const std::string& s,unsigned begin,unsigned length,char fill) {
    auto part=s.substr(std::min<std::size_t>(begin-1,s.size()),length);
    part.resize(length,fill);
    return part;
}

} // namespace

void appendBarcodeTags(const SoloOptions& opt,const Barcodes& barcodes,const BarcodeRead& r,Match m,
                       std::span<SamRecord> records,const BarcodeParts* parts) {
    if (records.empty()) return;
    // Unmapped BAM records use this fixed order. Mapped records are
    // subsequently reordered by AttributeWriter along with the other tags.
    const auto add=[&](std::string_view name,std::string value,char type='Z') {
        for (auto& rec : records) rec.tags.push_back({{name[0],name[1]},type,value});
    };
    const auto has=[&](std::string_view name) {
        return std::find(opt.raw_tags.begin(),opt.raw_tags.end(),name)!=opt.raw_tags.end();
    };
    if (has("CR")) add("CR",parts ? parts->cb : slice(r.sequence,opt.cb_start,opt.cb_len,'N'));
    if (has("CY")) add("CY",parts ? parts->quality : slice(r.quality,opt.cb_start,opt.cb_len,'H'));
    if (has("CB")) add("CB",m.status==Exact || m.status==Single ? barcodes.label(m.cell) : "-");
    if (has("UR")) add("UR",parts ? parts->umi : slice(r.sequence,opt.umi_start,opt.umi_len,'N'));
    if (has("UY")) add("UY",parts ? parts->umi_quality : slice(r.quality,opt.umi_start,opt.umi_len,'H'));
    if (has("sM")) add("sM",std::to_string(statusCode(m)),'i');
    if (has("sS")) add("sS",r.sequence);
    if (has("sQ")) add("sQ",r.quality);
}

void ReadTags::resize(std::size_t count) {
    cells_.assign(count,UINT64_MAX);
    umis_.assign(count,UINT32_MAX);
}

void ReadTags::set(std::size_t ordinal,std::uint64_t cell,std::uint32_t umi) {
    cells_.at(ordinal)=cell;
    umis_[ordinal]=umi;
}

void ReadTags::append(std::size_t ordinal,const Barcodes& barcodes,unsigned n,std::string& bytes) const {
    const auto cell=cells_.at(ordinal);
    auto umi=umis_[ordinal];
    bytes+="CBZ";
    if (cell==UINT64_MAX) bytes+='-';
    else bytes+=barcodes.label(cell);
    bytes+='\0';
    bytes+="UBZ";
    if (umi==UINT32_MAX) bytes+='-';
    else {
        const auto start=bytes.size();
        bytes.resize(start+n);
        while (n) {
            bytes[start+--n]="ACGT"[umi&3];
            umi>>=2;
        }
    }
    bytes+='\0';
}

} // namespace krinon::star2711b::solo
