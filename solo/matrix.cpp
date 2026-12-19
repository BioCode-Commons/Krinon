#include "matrix.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>

namespace krinon::star2711b::solo {
namespace {
using Path=std::filesystem::path;
std::ofstream openFile(const Path& path) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    return out;
}

template<std::size_t N>
void writeStats(const Path& path,const std::array<std::uint64_t,N>& stats,
                const std::array<const char*,N>& labels) {
    auto out=openFile(path);
    for (unsigned i=0;i<N;++i)
        out << std::setw(50) << labels[i] << std::setw(15) << stats[i] << '\n';
    out.close();
}

void writeMatrix(const Path& dir,const SoloOptions& o,const Barcodes& cb,
                 std::span<const GeneInfo> genes,std::span<const Column> columns,
                 std::uint64_t threshold) {
    std::filesystem::create_directories(dir);
    auto features=openFile(dir/o.names[1]);
    for (const auto& g : genes) {
        features << g.id << '\t' << (g.name.empty() ? g.id : g.name);
        if (o.field3!="-") features << '\t' << o.field3;
        features << '\n';
    }
    features.close();
    auto labels=openFile(dir/o.names[2]);
    const bool whitelist=!threshold && cb.known();
    std::uint64_t entries=0,n=0;
    if (whitelist)
        for (std::uint64_t i=0;i<cb.size();++i) labels << cb.label(i) << '\n';
    for (const auto& c : columns) {
        if (c.total<threshold) continue;
        if (!whitelist) labels << cb.label(c.cell) << '\n';
        entries+=c.entries.size();
        ++n;
    }
    labels.close();
    auto out=openFile(dir/o.names[3]);
    out << "%%MatrixMarket matrix coordinate integer general\n%\n"
        << genes.size() << ' ' << (whitelist ? cb.size() : n) << ' ' << entries << '\n';
    std::uint64_t index=0;
    for (const auto& c : columns) {
        if (c.total<threshold) continue;
        const auto col=whitelist ? c.cell+1 : ++index;
        for (auto x : c.entries) out << x.gene+1 << ' ' << col << ' ' << x.count << '\n';
    }
    out.close();
}

std::uint64_t median(std::vector<std::uint64_t>& nums) {
    if (nums.empty()) return 0;
    auto it=nums.begin()+nums.size()/2;
    std::nth_element(nums.begin(),it,nums.end());
    return *it;
}

void filtered(const Path& dir,std::string_view name,const SoloOptions& opt,const Barcodes& cb,
              std::span<const GeneInfo> genes,std::span<const Column> columns,
              std::uint64_t unique,std::ostream& out) {
    std::vector<std::uint64_t> totals,reads,detected;
    std::vector<bool> seen(genes.size());
    for (const auto& col : columns) totals.push_back(col.total);
    std::sort(totals.begin(),totals.end(),std::greater<>{});
    auto sorted=openFile(dir/"UMIperCellSorted.txt");
    for (auto total : totals) if (total) sorted << total << '\n';
    sorted.close();

    std::uint64_t cutoff=1,all_reads=0,all_umi=0,all_genes=0;
    if (!totals.empty()) {
        const auto& filter=opt.cells;
        const bool top=filter.mode==CellFilter::Top;
        const std::size_t rank=top ? filter.cells : std::llround(filter.cells*(1-filter.percentile));
        const auto upper=totals[std::min(rank,totals.size()-1)];
        cutoff=std::max<std::uint64_t>(1,top ? upper : std::llround(upper/filter.ratio));
        writeMatrix(dir/"filtered",opt,cb,genes,columns,cutoff);
    }
    for (const auto& col : columns) {
        if (col.total<cutoff) continue;
        reads.push_back(col.reads);
        detected.push_back(col.entries.size());
        all_reads+=col.reads;
        all_umi+=col.total;
        all_genes+=col.entries.size();
        for (const auto& x : col.entries) seen[x.gene]=true;
    }
    const auto n=reads.size();
    out << "Estimated Number of Cells," << n
        << "\nUnique Reads in Cells Mapped to " << name << "," << all_reads
        << "\nFraction of Unique Reads in Cells," << double(all_reads)/unique
        << "\nMean Reads per Cell," << (n ? all_reads/n : 0)
        << "\nMedian Reads per Cell," << median(reads)
        << "\nUMIs in Cells," << all_umi
        << "\nMean UMI per Cell," << (n ? all_umi/n : 0)
        << "\nMedian UMI per Cell," << (n ? totals[n/2] : 0)
        << "\nMean " << name << " per Cell," << (n ? all_genes/n : 0)
        << "\nMedian " << name << " per Cell," << median(detected)
        << "\nTotal " << name << " Detected," << std::count(seen.begin(),seen.end(),true) << '\n';
}
} // namespace

void writeBarcodeStats(const Path& path,const BarcodeStats& stats) {
    writeStats(path,stats,{"noNoAdapter","noNoUMI","noNoCB","noNinCB","noNinUMI","noUMIhomopolymer",
        "noNoWLmatch","noTooManyMM","noTooManyWLmatches","yesWLmatchExact",
        "yesOneWLmatchWithMM","yesMultWLmatchWithMM"});
}

void writeFeature(const Path& dir,std::string_view name,const SoloOptions& opt,const Barcodes& cb,
                  std::span<const GeneInfo> genes,std::vector<Column>& columns,
                  FeatureStats stats,const BarcodeStats& bar,const QualityStats& q,const StatsDelta& run) {
    std::sort(columns.begin(),columns.end(),[](const auto& a,const auto& b){return a.cell<b.cell;});
    for (const auto& col : columns) {
        stats[Matched]+=col.reads;
        stats[Unique]+=col.reads;
        stats[Umis]+=col.total;
        stats[Cells]+=(col.total>0);
    }
    writeMatrix(dir/"raw",opt,cb,genes,columns,0);
    writeStats(dir/"Features.stats",stats,{"noUnmapped","noNoFeature","MultiFeature",
        "subMultiFeatureMultiGenomic","noTooManyWLmatches","noMMtoWLwithoutExact",
        "yesWLmatch","yessubWLmatchExact","yessubWLmatch_UniqueFeature","yesCellBarcodes","yesUMIs"});
    const auto invalid=std::accumulate(bar.begin(),bar.begin()+Exact,stats[Unresolved]+stats[Unsupported]);
    auto out=openFile(dir/"Summary.csv");
    out << "Number of Reads," << run.reads
        << "\nReads With Valid Barcodes," << 1.0-double(invalid)/run.reads
        << "\nSequencing Saturation," << 1.0-double(stats[Umis])/stats[Unique]
        << "\nQ30 Bases in CB+UMI," << double(q.barcode_q30)/(run.reads*(opt.cb_len+opt.umi_len))
        << "\nQ30 Bases in RNA read," << double(q.rna_q30)/q.rna_total
        << "\nReads Mapped to Genome: Unique+Multiple," << double(run.mapped_unique+run.mapped_multiple)/run.reads
        << "\nReads Mapped to Genome: Unique," << double(run.mapped_unique)/run.reads
        << "\nReads Mapped to " << name << ": Unique+Multiple " << name << ",NoMulti"
        << "\nReads Mapped to " << name << ": Unique " << name << ',' << double(stats[Unique])/run.reads << '\n';
    if (opt.cells.mode!=CellFilter::None)
        filtered(dir,name,opt,cb,genes,columns,stats[Unique],out);
    out.close();
}

} // namespace krinon::star2711b::solo
