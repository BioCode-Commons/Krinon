#include "junctions.hpp"
#include "smartseq.hpp"

#include <charconv>

namespace krinon::star2711b::solo {
namespace {
// A sequence barcode of at most 31 bases uses the low 62 bits.
constexpr auto exact=std::uint64_t{1}<<62;
constexpr auto cell_mask=exact-1;

std::string_view field(std::string_view& line) {
    const auto tab=line.find('\t');
    if (tab==line.npos) throw std::runtime_error("invalid splice junction table");
    const auto s=line.substr(0,tab);
    line.remove_prefix(tab+1);
    return s;
}

std::uint64_t coordinate(std::string_view& line) {
    const auto s=field(line);
    std::uint64_t value;
    auto [ptr,error]=std::from_chars(s.data(),s.data()+s.size(),value);
    if (error!=std::errc{} || ptr!=s.data()+s.size() || !value)
        throw std::runtime_error("invalid splice junction coordinate");
    return value;
}
} // namespace

JunctionCounter::JunctionCounter(const ReferenceMetadata& ref) {
    for (const auto& chr : ref.chromosomes) chromosomes_.emplace(chr.name,chr.start.value);
}

void JunctionCounter::add(const SoloOptions& opt,const Match& m,const BarcodeRead& read,
                          std::span<const SamRecord> records,bool mapped,bool multi,std::uint64_t position) {
    if (!mapped) { increment(stats[Unmapped]); return; }
    if (multi) {
        increment(stats[Ambiguous]);
        increment(stats[AmbiguousMulti]);
        return;
    }
    bool found=false;
    for (const auto& r : records) {
        if (r.flag&4) continue;
        auto pos=r.position_1based-1;
        for (const auto op : r.cigar) {
            switch (op.operation) {
            case 'N': {
                if (op.length>UINT32_MAX) throw std::length_error("junction gap exceeds 32 bits");
                Hit h{m.cell,chromosomes_.at(r.rname)+pos,opt.smart ? position : m.umi,std::uint32_t(op.length)};
                if (m.status==Multiple) unresolved_.push({h,read,opt});
                else {
                    h.cell|=m.status==Exact ? exact : requires_exact;
                    partitions_[partitionIndex(m.cell)].push(h);
                }
                found=true;
                [[fallthrough]];
            }
            case 'M': case '=': case 'X': case 'D': pos+=op.length; break;
            }
        }
    }
    if (!found) increment(stats[Missing]);
}

std::uint32_t JunctionCounter::row(const Hit& hit) const {
    const Site key{hit.start,hit.gap};
    const auto it=std::lower_bound(sites_.begin(),sites_.end(),key);
    return it!=sites_.end() && *it==key ? std::uint32_t(it-sites_.begin()) : UINT32_MAX;
}

void JunctionCounter::prepare(std::span<const std::byte> table,const Barcodes& barcodes,const SoloOptions& opt) {
    if (!table.empty()) table_={reinterpret_cast<const char*>(table.data()),table.size()};
    auto rest=table_;
    while (!rest.empty()) {
        const auto end=rest.find('\n');
        auto line=rest.substr(0,end);
        const auto base=chromosomes_.at(field(line));
        const auto start=coordinate(line),last=coordinate(line);
        if (last<start || last-start>=UINT32_MAX || sites_.size()==UINT32_MAX)
            throw std::length_error("unsupported splice junction table size");
        sites_.emplace_back(base+start-1,std::uint32_t(last-start+1));
        if (end==rest.npos) break;
        rest.remove_prefix(end+1);
    }
    if (!std::is_sorted(sites_.begin(),sites_.end())) throw std::runtime_error("unordered splice junction table");
    unresolved_.drain([&](auto& part) {
        for (auto& p : part) {
            p.hit.cell=p.resolve(barcodes,opt.cb_len);
            if (p.hit.cell!=UINT64_MAX) partitions_[partitionIndex(p.hit.cell)].push(p.hit);
            else if (row(p.hit)!=UINT32_MAX) ++stats[Unresolved];
        }
    });
}

void JunctionCounter::count(std::size_t partition,const Barcodes& barcodes,const SoloOptions& opt,
                            std::vector<Column>& columns) {
    auto hits=partitions_[partition].take();
    if (opt.smart) {
        std::vector<PositionHit> positions;
        positions.reserve(hits.size());
        for (const auto& h : hits) {
            const auto id=row(h);
            if (id!=UINT32_MAX) positions.push_back({h.umi,std::uint32_t(h.cell),id});
        }
        increment(stats[ExactMatch],positions.size());
        countPositions(positions,opt,columns);
        return;
    }
    std::sort(hits.begin(),hits.end(),[](const Hit& a,const Hit& b) {
        return (a.cell&cell_mask)<(b.cell&cell_mask);
    });
    std::vector<Molecule> molecules;
    for (std::size_t i=0;i<hits.size();) {
        const auto cell=hits[i].cell&cell_mask;
        molecules.clear();
        do {
            const auto& hit=hits[i++];
            const auto id=row(hit);
            if (id==UINT32_MAX) continue;
            if ((hit.cell&requires_exact) && !barcodes.accept(cell)) {
                increment(stats[Unsupported]);
                continue;
            }
            if (hit.cell&exact) increment(stats[ExactMatch]);
            molecules.push_back({id,std::uint32_t(hit.umi),1});
        } while (i<hits.size() && (hits[i].cell&cell_mask)==cell);
        if (!molecules.empty()) columns.push_back(countMolecules(cell,molecules,opt));
        // With unrestricted barcodes, each barcode observed before SJ filtering keeps its column
        // even if all its junctions are filtered out.
        else if (!barcodes.known()) columns.push_back({cell});
    }
}

} // namespace krinon::star2711b::solo
