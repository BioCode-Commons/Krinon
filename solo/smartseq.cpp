#include "smartseq.hpp"

#include <tuple>

namespace krinon::star2711b::solo {

std::uint64_t extendedSpan(std::span<const SamRecord> records,const SmartRead& input,bool projected) {
    std::uint64_t left=0,right=0,first=0,minimum=UINT64_MAX;
    bool started=false;
    for (const auto& r : records) {
        if (r.flag&4) continue;
        const auto mate=r.mate==MateId::Second ? 1u : 0u;
        const auto trim=(r.flag&16) ? input.trim3[mate] : input.trim5[mate];
        auto pos=r.position_1based-1;
        minimum=std::min(minimum,pos);
        auto offset=std::uint64_t(r.read_origin)-trim;
        for (const auto& op : r.cigar) {
            switch (op.operation) {
            case 'N': case 'D': pos+=op.length; break;
            case 'I': case 'S': offset+=op.length; break;
            case 'M': case '=': case 'X':
                if (!started) { first=pos; left=pos-offset; started=true; }
                right=pos+input.length-offset;
                offset+=op.length;
                pos+=op.length;
                break;
            }
        }
    }
    // STAR keeps the merged genomic start in cStart but computes the
    // length from the first and last blocks in paired alignment order.
    const auto start=projected ? left-(first-minimum) : left;
    return (start<<32)|(right-left);
}

void countPositions(std::vector<PositionHit>& hits,const SoloOptions& options,std::vector<Column>& columns) {
    std::sort(hits.begin(),hits.end(),[](const auto& a,const auto& b){
        return std::tie(a.cell,a.feature,a.span)<std::tie(b.cell,b.feature,b.span);
    });
    for (std::size_t i=0;i<hits.size();) {
        const auto cell=hits[i].cell;
        auto& column=columns.emplace_back();
        column.cell=cell;
        do {
            auto feature=hits[i].feature;
            std::uint32_t total=0,distinct=0;
            do {
                ++distinct;
                const auto span=hits[i].span;
                do { ++i; ++total; }
                while (i<hits.size() && hits[i].cell==cell && hits[i].feature==feature && hits[i].span==span);
            } while (i<hits.size() && hits[i].cell==cell && hits[i].feature==feature);
            const auto main=options.dedup==UmiDedup::Exact ? distinct : total;
            column.entries.push_back({feature,main});
            if (options.dedup_modes.size()>1)
                column.other.push_back(options.dedup==UmiDedup::Exact ? total : distinct);
            column.total+=main;
            column.reads+=total;
        } while (i<hits.size() && hits[i].cell==cell);
    }
}

void SmartSeq::add(std::size_t feature,PositionHit hit) {
    groups_[feature][partitionIndex(hit.cell)].push(hit);
}

void SmartSeq::count(std::size_t feature,std::size_t partition,const SoloOptions& opt,
                     std::vector<Column>& columns) {
    auto hits=groups_[feature][partition].take();
    countPositions(hits,opt,columns);
}

} // namespace krinon::star2711b::solo
