#include "transcript_index.hpp"

#include <algorithm>

namespace krinon::star2711b {

// Follow STAR's minimum flank test for velocity. Indels extend a block,
// splice skips and mate boundaries start a new block. Only unique genomic
// alignments enter this classifier.
void TranscriptIndex::velocity(std::span<const SamRecord> records,unsigned strand,bool projected_pair,
                               std::vector<VelocityMatch>& matches) const {
    using V=VelocityMatch;
    matches.clear();
    struct Block { std::uint64_t first,last; };
    std::vector<Block> blocks;
    blocks.reserve(4);
    bool reverse=false,spliced=false;
    for (const auto& r : records) {
        if (r.flag&4) continue;
        reverse=bool(r.flag&16)!=(r.mate==MateId::Second);
        auto pos=chromosomes_.at(r.rname)+r.position_1based-1;
        bool start=true;
        for (const auto op : r.cigar) {
            switch (op.operation) {
            case 'N':
                // STAR projects the merged blocks and their splice coordinates
                // but leaves the paired transcript's sjYes flag at its default.
                spliced=!projected_pair;
                start=true;
                [[fallthrough]];
            case 'D': pos+=op.length; break;
            case 'M': case '=': case 'X':
                if (start) blocks.push_back({pos,0});
                start=false;
                pos+=op.length;
                blocks.back().last=pos-1;
                break;
            }
        }
    }
    if (blocks.empty()) return;
    auto it=std::upper_bound(transcripts_.begin(),transcripts_.end(),blocks.front().first,
        [](auto pos,const TranscriptInfo& x){return pos<x.start;});
    while (it!=transcripts_.begin()) {
        const auto& tr=*--it;
        if (tr.max_end<=blocks.back().last) break;
        if (tr.end<=blocks.back().last || (strand && tr.strand!=1u+(strand==1 ? reverse : !reverse)))
            continue;
        const auto first=exons_.begin()+tr.first, end=first+tr.count;
        bool exonic=false,intronic=false,span=false,valid=true;
        for (const auto& block : blocks) {
            // With a protruding mate an interior block can cross the
            // transcript limit even if the outer two endpoints fit.
            // Treat it as spanning instead of indexing beyond the exons.
            if (block.first<tr.start || block.first>=tr.end) {
                span=true;
                valid=!spliced;
                break;
            }
            const auto left=block.first-tr.start,right=block.last-tr.start;
            const auto next=std::upper_bound(first,end,left,[](auto x,const Exon& e){return x<e.start;});
            if (next==first) { valid=false; break; }
            if (next==end) { exonic=true; break; }
            constexpr std::uint64_t flank=6;
            if (right-left<flank) continue;
            const auto last=(next-1)->end-1;
            if (left+flank<=last) {
                if (right<=last+flank) exonic=true;
                else span=true;
            } else if (left+flank<next->start) {
                if (right>=next->start+flank) span=true;
                else if (right>last+flank) {
                    if (next->start-last>1000000) { valid=false; break; }
                    intronic=true;
                }
            } else if (right>next->end-1+flank) span=true;
            else if (right>=next->start+flank) exonic=true;
            if (spliced && (intronic || span)) { valid=false; break; }
        }
        if (!valid) continue;
        const std::uint8_t evidence=span ? V::Spanning|V::Exonic|V::Intronic :
            !intronic ? V::Exonic : exonic ? V::Mixed : V::Intronic;
        matches.push_back({std::uint32_t(it-transcripts_.begin()),evidence});
    }
    std::reverse(matches.begin(),matches.end());
}

} // namespace krinon::star2711b
