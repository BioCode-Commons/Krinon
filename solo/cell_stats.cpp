#include "cell_stats.hpp"
#include "partition.hpp"

#include <bit>
#include <fstream>

namespace krinon::star2711b::solo {
namespace {
enum Bit { MatchCB, Perfect, OneMismatch, MultiMismatch, GenomeU, GenomeM, FeatureU, FeatureM,
           Exonic, Intronic, ExonicAS, IntronicAS, Mito, CountedU, CountedM };
constexpr std::array labels{"cbMatch","cbPerfect","cbMMunique","cbMMmultiple","genomeU","genomeM",
    "featureU","featureM","exonic","intronic","exonicAS","intronicAS","mito","countedU","countedM"};
constexpr unsigned bit(Bit i) { return 1u<<i; }

void writeTotals(std::ostream& out,const Column* col,std::size_t stride) {
    if (!col) { out << "\t0\t0\t0\t0\n"; return; }
    double nonunique=0;
    std::size_t extra=0;
    if (col->weighted) {
        const auto& counts=*col->weighted;
        auto u=col->entries.begin();
        for (std::size_t j=0;j<counts.genes.size();++j) {
            while (u!=col->entries.end() && u->gene<counts.genes[j]) ++u;
            extra+=u==col->entries.end() || u->gene!=counts.genes[j];
            nonunique+=counts.weights[j*stride];
        }
    }
    out << '\t' << col->total << '\t' << col->entries.size() << '\t' << nonunique << '\t' << extra << '\n';
}
} // namespace

ReadFlags CellStats::begin(std::span<const SamRecord> records,bool mapped,bool multi,BarcodeStatus status) const {
    unsigned flags=bit(MatchCB);
    if (status==Exact) flags|=bit(Perfect);
    if (status==Single) flags|=bit(OneMismatch);
    if (status==Multiple) flags|=bit(MultiMismatch);
    if (mapped) {
        flags|=bit(multi ? GenomeM : GenomeU);
        for (const auto& r : records) {
            if (r.flag&4) continue;
            const auto& names=opt_.mitochondrial;
            if (std::find(names.begin(),names.end(),r.rname)!=names.end()) {
                flags|=bit(Mito);
                break;
            }
        }
    }
    ReadFlags result;
    result.fill(flags);
    return result;
}

void CellStats::annotate(ReadFlags& flags,std::size_t i,int gene,bool exonic,unsigned priority) const {
    auto& f=flags[i];
    if (gene>=0) f|=bit(FeatureU);
    else if (gene==GeneAssignment::ambiguous) f|=bit(FeatureM);
    switch (opt_.features[i]) {
    case GeneFeature::Gene:
        if (gene!=GeneAssignment::missing) f|=bit(Exonic);
        break;
    case GeneFeature::ExonFirst:
        if (gene!=GeneAssignment::missing) f|=bit(exonic ? Exonic : Intronic);
        break;
    case GeneFeature::Ex50pAS:
        if (priority<4) f|=bit(priority%2 ? ExonicAS : Exonic);
        else if (priority<6) f|=bit(priority%2 ? IntronicAS : Intronic);
        break;
    case GeneFeature::Full: break;
    }
}

void CellStats::add(std::uint64_t cell,const ReadFlags& flags) {
    auto& bucket=buckets_[partitionIndex(cell)];
    std::lock_guard lock(bucket.mutex);
    auto& counts=bucket.cells[cell];
    if (counts.empty()) counts.resize(opt_.features.size());
    for (std::size_t i=0;i<counts.size();++i) {
        unsigned f=flags[i];
        if (cell==UINT64_MAX) f&=~(bit(Perfect)|bit(OneMismatch)|bit(MultiMismatch));
        else if (f&bit(FeatureU)) f|=bit(CountedU);
        else if (!opt_.distributions.empty() && (f&bit(FeatureM))) f|=bit(CountedM);
        for (;f;f&=f-1) ++counts[i][std::countr_zero(f)];
    }
}

void CellStats::write(const std::filesystem::path& dir,std::size_t index,const Barcodes& barcodes,
                      std::span<const Column> columns) const {
    std::ofstream out(dir/"CellReads.stats");
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out << "CB";
    for (auto name : labels) out << '\t' << name;
    out << "\tnUMIunique\tnGenesUnique\tnUMImulti\tnGenesMulti\n";
    std::vector<std::pair<std::uint64_t,const Totals*>> cells;
    Totals rejected{};
    for (const auto& bucket : buckets_) {
        for (const auto& [id,counts] : bucket.cells) {
            if (id==UINT64_MAX) rejected=counts[index];
            else cells.emplace_back(id,&counts[index]);
        }
    }
    std::sort(cells.begin(),cells.end());
    out << "CBnotInPasslist";
    for (auto x : rejected) out << '\t' << x;
    out << "\t0\t0\t0\t0\n";
    const auto stride=opt_.distributions.size()*std::max<std::size_t>(1,opt_.dedup_modes.size());
    auto col=columns.begin();
    for (const auto& [id,totals] : cells) {
        while (col!=columns.end() && col->cell<id) ++col;
        const bool found=col!=columns.end() && col->cell==id;
        if (!barcodes.known() && !found) continue;
        out << barcodes.label(id);
        for (auto x : *totals) out << '\t' << x;
        writeTotals(out,found ? &*col : nullptr,stride);
    }
    out.close();
}

} // namespace krinon::star2711b::solo
