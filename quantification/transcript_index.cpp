#include "transcript_index.hpp"

#include <algorithm>
#include <fstream>
#include <stdexcept>

namespace krinon::star2711b {

TranscriptIndex::TranscriptIndex(const std::filesystem::path& dir,const ReferenceMetadata& ref,
                                 std::size_t gene_count) {
    for (const auto& chr : ref.chromosomes) chromosomes_.emplace(chr.name,chr.start.value);
    std::ifstream ex(dir/"exonInfo.tab"), tr(dir/"transcriptInfo.tab");
    std::size_t n=0;
    if (!(ex>>n) || !n || n>UINT32_MAX) throw std::runtime_error("invalid exonInfo.tab");
    exons_.resize(n);
    for (auto& x : exons_) {
        if (!(ex>>x.start>>x.end>>x.offset) || x.start>x.end || x.end==UINT32_MAX)
            throw std::runtime_error("invalid exonInfo.tab row");
        ++x.end;
    }
    if (!(tr>>n) || !n || n>UINT32_MAX) throw std::runtime_error("invalid transcriptInfo.tab");
    transcripts_.resize(n);
    std::uint64_t max_end=0, previous=0;
    for (auto& x : transcripts_) {
        if (!(tr>>x.name>>x.start>>x.end>>x.max_end>>x.strand>>x.count>>x.first>>x.gene)
            || x.start<previous || x.end<x.start || x.end>=ref.real_genome_end.value
            || x.strand>2 || x.gene>=gene_count || !x.count
            || std::uint64_t(x.first)+x.count>exons_.size())
            throw std::runtime_error("transcript annotation is inconsistent with the index");
        previous=x.start;
        x.max_end=max_end=std::max(max_end,++x.end);
        const auto& last=exons_[x.first+x.count-1];
        x.length=last.offset+(last.end-last.start);
    }
}

bool TranscriptIndex::locate(const TranscriptInfo& tr,const SamRecord& r,std::uint64_t start,
                             std::uint32_t& left,std::uint32_t& right) const {
    if (start<tr.start || start>=tr.end) return false;
    auto pos=start-tr.start;
    auto first=exons_.begin()+tr.first, end=first+tr.count;
    auto exon=std::lower_bound(first,end,pos,[](const Exon& x,auto p){return x.end<=p;});
    if (exon==end || pos<exon->start) return false;
    left=exon->offset+(pos-exon->start);
    for (const auto& op : r.cigar) {
        switch (op.operation) {
        case 'M': case '=': case 'X': case 'D':
            pos+=op.length;
            if (pos>exon->end) return false;
            break;
        case 'N':
            if (pos!=exon->end || ++exon==end) return false;
            pos+=op.length;
            if (pos!=exon->start) return false;
            break;
        }
    }
    right=exon->offset+(pos-exon->start);
    return true;
}

GeneAssignment TranscriptIndex::assign(std::span<const SamRecord> records) const {
    return scan(records,nullptr);
}

GeneAssignment TranscriptIndex::scan(std::span<const SamRecord> records,
                                     std::vector<TranscriptMatch>* matches,GeneCandidates* list,
                                     TranscriptEnds* ends) const {
    GeneAssignment genes;
    genes.candidates=list;
    while (!records.empty()) {
        const auto ordinal=records.front().alignment_ordinal;
        std::size_t n=0;
        std::array<const SamRecord*,2> mates{};
        std::array<std::uint64_t,2> starts{};
        std::size_t mapped=0;
        do {
            const auto& r=records[n++];
            if (r.flag&4) continue;
            mates.at(mapped)=&r;
            starts[mapped++]=chromosomes_.at(r.rname)+r.position_1based-1;
        } while (n<records.size() && records[n].alignment_ordinal==ordinal);
        records=records.subspan(n);
        if (!mapped) continue;
        const auto start=mapped==2 ? std::min(starts[0],starts[1]) : starts[0];
        const bool reverse=bool(mates[0]->flag&16)!=(mates[0]->mate==MateId::Second);
        auto it=std::upper_bound(transcripts_.begin(),transcripts_.end(),start,
            [](auto pos,const TranscriptInfo& x){return pos<x.start;});
        while (it!=transcripts_.begin()) {
            const auto& tr=*--it;
            if (tr.max_end<=start) break;
            TranscriptMatch hit{&tr};
            if (!locate(tr,*mates[0],starts[0],hit.begin[0],hit.end[0]) ||
                (mapped==2 && !locate(tr,*mates[1],starts[1],hit.begin[1],hit.end[1]))) continue;
            if (matches) matches->push_back(hit);
            if (ends && (!ends->strand || tr.strand==1u+(ends->strand==1 ? reverse : !reverse))) {
                const auto distance=tr.strand==1 ? tr.length-hit.end[mapped-1] : hit.begin[0];
                ends->hits.push_back({std::uint32_t(it-transcripts_.begin()),distance});
            }
            genes.add(tr.gene,tr.strand,reverse);
        }
    }
    return genes;
}

// STAR ranks complete, splice-compatible exon coverage above strict
// majority coverage, then intronic overlap. At each level a sense hit wins
// a tie. A better antisense hit suppresses weaker sense hits.
int TranscriptIndex::exonPriority(std::span<const SamRecord> records,unsigned strand,
                                  GeneCandidates* list,unsigned* priority) const {
    struct Block {
        std::uint64_t start,end;
        bool splice_before,splice_after;
    };
    std::vector<Block> blocks;
    blocks.reserve(4);
    unsigned best=6;
    int gene=GeneAssignment::missing;
    while (!records.empty()) {
        const auto ordinal=records.front().alignment_ordinal;
        blocks.clear();
        bool reverse=false;
        std::uint64_t bases=0;
        do {
            const auto& r=records.front();
            records=records.subspan(1);
            if (r.flag&4) continue;
            reverse=bool(r.flag&16)!=(r.mate==MateId::Second);
            auto pos=chromosomes_.at(r.rname)+r.position_1based-1;
            bool splice=false;
            for (const auto op : r.cigar) {
                switch (op.operation) {
                case 'M': case '=': case 'X':
                    blocks.push_back({pos,pos+op.length,splice,false});
                    bases+=op.length;
                    splice=false;
                    pos+=op.length;
                    break;
                case 'N':
                    if (!blocks.empty()) blocks.back().splice_after=true;
                    splice=true;
                    [[fallthrough]];
                case 'D': pos+=op.length; break;
                }
            }
        } while (!records.empty() && records.front().alignment_ordinal==ordinal);
        if (blocks.empty()) continue;
        auto it=std::upper_bound(transcripts_.begin(),transcripts_.end(),blocks.front().start,
            [](auto pos,const TranscriptInfo& x){return pos<x.start;});
        while (it!=transcripts_.begin()) {
            const auto& tr=*--it;
            if (tr.max_end<blocks.back().end) break;
            if (tr.end<blocks.back().end) continue;
            const bool sense=!strand || tr.strand==1u+(strand==1 ? reverse : !reverse);
            if (!sense && !best) continue;

            // Both mates use one forward traversal, including overlapping mates.
            const auto first=exons_.begin()+tr.first, end=first+tr.count;
            auto exon=std::lower_bound(first,end,blocks.front().start-tr.start,
                [](const Exon& x,auto p){return x.end<=p;});
            auto block=blocks.begin();
            std::uint64_t overlap=0;
            bool compatible=true,inside=true;
            while (block!=blocks.end() && exon!=end) {
                const auto left=tr.start+exon->start,right=tr.start+exon->end;
                if (block->start<tr.start || block->end>tr.end) { inside=false; break; }
                if (block->start>=right) {
                    if (block->splice_before) compatible=false;
                    ++exon;
                } else if (block->end<=left) {
                    compatible=false;
                    ++block;
                } else {
                    overlap+=std::min(block->end,right)-std::max(block->start,left);
                    if ((block->splice_before && block->start!=left) ||
                        (block->splice_after && block->end!=right)) compatible=false;
                    if (block->end>=right) ++exon;
                    if (block->end<=right) ++block;
                }
            }
            if (!inside) continue;
            const unsigned rank=(overlap==bases && compatible ? 0u : overlap>bases/2 ? 2u : 4u)+!sense;
            if (rank<best) {
                gene=sense ? int(tr.gene) : GeneAssignment::missing;
                best=rank;
                if (priority) *priority=rank;
                if (list) {
                    list->ids.clear();
                    if (sense) list->ids.push_back(tr.gene);
                }
            } else if (rank==best && sense && gene!=int(tr.gene)) {
                gene=GeneAssignment::ambiguous;
                if (list) list->ids.push_back(tr.gene);
                else if (!best) return gene;
            }
        }
    }
    return gene;
}

} // namespace krinon::star2711b
