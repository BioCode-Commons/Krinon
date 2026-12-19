#include "gene_counts.hpp"

#include <algorithm>
#include <atomic>
#include <charconv>
#include <fstream>
#include <stdexcept>
#include <tuple>

namespace krinon::star2711b {
namespace {
std::size_t tableSize(std::ifstream& input,const std::filesystem::path& path) {
    input.open(path);
    std::size_t size=0;
    if (!(input>>size) || !size || size>INT32_MAX)
        throw std::runtime_error("missing or invalid annotation: "+path.string());
    input.ignore(std::numeric_limits<std::streamsize>::max(),'\n');
    return size;
}

std::uint64_t nextNumber(std::string_view& line) {
    while (!line.empty() && (line.front()=='\t' || line.front()==' ')) line.remove_prefix(1);
    std::uint64_t value{};
    const auto [end,ec]=std::from_chars(line.data(),line.data()+line.size(),value);
    if (ec!=std::errc{}) throw std::runtime_error("invalid exonGeTrInfo.tab row");
    line.remove_prefix(end-line.data());
    return value;
}
} // namespace

GeneIndex::GeneIndex(const std::filesystem::path& directory, const ReferenceMetadata& metadata, Mode mode) {
    for (const auto& chr : metadata.chromosomes) chromosomes_.emplace(chr.name,chr.start.value);
    std::ifstream gene_input, exon_input;
    const auto genes=tableSize(gene_input,directory/"geneInfo.tab");
    genes_.reserve(genes);
    std::string line;
    for (std::size_t i=0;i<genes;++i) {
        if (!std::getline(gene_input,line)) throw std::runtime_error("short geneInfo.tab");
        const auto name=line.find('\t'), type=line.find('\t',name+1);
        if (name==line.npos || type==line.npos) throw std::runtime_error("invalid geneInfo.tab row");
        genes_.push_back({line.substr(0,name),line.substr(name+1,type-name-1),line.substr(type+1)});
    }
    if (mode==Mode::Names) return;
    const auto n=tableSize(exon_input,directory/"exonGeTrInfo.tab");
    intervals_.reserve(n);
    for (std::size_t i=0;i<n;++i) {
        if (!std::getline(exon_input,line)) throw std::runtime_error("short exonGeTrInfo.tab");
        std::string_view row(line);
        auto begin=nextNumber(row), end=nextNumber(row), strand=nextNumber(row), gene=nextNumber(row);
        if (begin>end || end>=metadata.real_genome_end.value || strand>2 || gene>=genes)
            throw std::runtime_error("exon annotation is inconsistent with the index");
        intervals_.push_back({begin,end+1,0,int(gene),unsigned(strand)});
    }
    std::sort(intervals_.begin(),intervals_.end(),[](const auto& a,const auto& b) {
        return std::tie(a.gene,a.strand,a.start)<std::tie(b.gene,b.strand,b.start);
    });
    std::size_t size=0;
    for (const auto& x : intervals_) {
        if (size && intervals_[size-1].gene==x.gene && intervals_[size-1].strand==x.strand &&
            (mode==Mode::GeneSpans || intervals_[size-1].end>=x.start))
            intervals_[size-1].end=std::max(intervals_[size-1].end,x.end);
        else intervals_[size++]=x;
    }
    intervals_.resize(size);
    intervals_.shrink_to_fit();
    std::sort(intervals_.begin(),intervals_.end(),[](const auto& a,const auto& b) {
        return a.start<b.start;
    });
    std::uint64_t maximum=0;
    for (auto& x : intervals_) x.max_end=maximum=std::max(maximum,x.end);
    const auto count=(metadata.real_genome_end.value>>bin_bits)+2;
    bins_.reserve(count);
    std::size_t first=0;
    for (std::size_t i=0;i<count;++i) {
        while (first<size && (intervals_[first].start>>bin_bits)<i) ++first;
        bins_.push_back(first);
    }
}

void GeneAssignment::add(int id,unsigned strand,bool reverse) {
    const auto merge=[&](int& target) {
        if (target==missing) target=id;
        else if (target!=id) target=ambiguous;
    };
    if (candidates && (!candidates->strand || !strand ||
        (candidates->strand==1)==(strand==1u+reverse))) candidates->ids.push_back(id);
    merge(gene[0]);
    if (!strand || strand==1u+reverse) merge(gene[1]);
    if (!strand || strand!=1u+reverse) merge(gene[2]);
}

void GeneIndex::query(std::uint64_t start,std::uint64_t end,bool reverse,GeneAssignment& out) const {
    if (start>=end) return;
    const auto bin=(end-1)>>bin_bits;
    if (bin+1>=bins_.size()) throw std::out_of_range("alignment outside annotated genome");
    auto lo=bins_[bin], hi=bins_[bin+1];
    while (lo<hi) {
        const auto mid=lo+(hi-lo)/2;
        if (intervals_[mid].start<end) lo=mid+1;
        else hi=mid;
    }
    while (lo && intervals_[lo-1].max_end>start) {
        const auto& x=intervals_[--lo];
        if (x.end>start) out.add(x.gene,x.strand,reverse);
    }
}

GeneAssignment GeneIndex::assign(std::span<const SamRecord> records,GeneCandidates* list) const {
    GeneAssignment result;
    result.candidates=list;
    for (const auto& r : records) {
        if (r.flag&4) continue;
        const bool reverse=bool(r.flag&16)!=(r.mate==MateId::Second);
        auto pos=chromosomes_.at(r.rname)+r.position_1based-1;
        for (const auto op : r.cigar) {
            switch (op.operation) {
            case 'M': case '=': case 'X':
                query(pos,pos+op.length,reverse,result);
                [[fallthrough]];
            case 'D': case 'N': pos+=op.length; break;
            }
        }
    }
    return result;
}

// ExonOverIntron falls back to complete containment of each paired hit.
// The outer boundaries follow the alignment block order, even for mates
// that extend beyond one another.
GeneAssignment GeneIndex::containing(std::span<const SamRecord> records,GeneCandidates* list) const {
    GeneAssignment result;
    result.candidates=list;
    while (!records.empty()) {
        const auto ordinal=records.front().alignment_ordinal;
        const SamRecord *first=nullptr, *last=nullptr;
        do {
            const auto& r=records.front();
            records=records.subspan(1);
            if (r.flag&4) continue;
            if (!first) first=&r;
            last=&r;
        } while (!records.empty() && records.front().alignment_ordinal==ordinal);
        if (!first) continue;
        const auto base=chromosomes_.at(first->rname);
        const auto start=base+first->position_1based-1;
        auto end=base+last->position_1based-1;
        for (const auto op : last->cigar)
            if (op.operation!='I' && op.operation!='S' && op.operation!='H') end+=op.length;
        const bool reverse=bool(first->flag&16)!=(first->mate==MateId::Second);
        const auto bin=start>>bin_bits;
        auto it=std::upper_bound(intervals_.begin()+bins_.at(bin),intervals_.begin()+bins_.at(bin+1),
            start,[](auto p,const Interval& x) { return p<x.start; });
        while (it!=intervals_.begin() && (it-1)->max_end>=end) {
            const auto& x=*--it;
            if (x.end>=end) result.add(x.gene,x.strand,reverse);
        }
    }
    return result;
}

GeneCounts::GeneCounts(const GeneIndex& index) : index_(index), counts_(index.genes().size()) {}

void GeneCounts::add(std::span<const SamRecord> records) {
    // The projector retains the original hit ordinal on each mate. A paired
    // hit counts once even if its mate overlaps another exon of this gene.
    if (records.empty() || std::any_of(records.begin(),records.end(),
            [](const auto& r) { return !(r.flag&4) && r.alignment_ordinal!=0; })) return;
    const auto assignment=index_.assign(records);
    for (unsigned i=0;i<3;++i) {
        const auto id=assignment.gene[i];
        if (id==GeneAssignment::missing) continue;
        auto& count=id==GeneAssignment::ambiguous ? ambiguous_[i] : counts_[id][i];
        std::atomic_ref(count).fetch_add(1,std::memory_order_relaxed);
    }
}

void GeneCounts::write(const std::filesystem::path& path, const StatsDelta& totals) const {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    const auto row=[&](std::string_view id,const Counts& count) {
        out << id << '\t' << count[0] << '\t' << count[1] << '\t' << count[2] << '\n';
    };
    const auto unmapped=totals.unmapped_short+totals.unmapped_mismatch+
                        totals.unmapped_other+totals.unmapped_multi;
    const auto multi=totals.mapped_multiple;
    row("N_unmapped",{unmapped,unmapped,unmapped});
    row("N_multimapping",{multi,multi,multi});
    Counts missing{};
    for (unsigned i=0;i<3;++i) {
        auto assigned=ambiguous_[i];
        for (const auto& gene : counts_) assigned+=gene[i];
        if (assigned>totals.mapped_unique) throw std::logic_error("gene counts exceed unique alignments");
        missing[i]=totals.mapped_unique-assigned;
    }
    row("N_noFeature",missing);
    row("N_ambiguous",ambiguous_);
    for (std::size_t i=0;i<counts_.size();++i) row(index_.genes()[i].id,counts_[i]);
    out.close();
}

} // namespace krinon::star2711b
