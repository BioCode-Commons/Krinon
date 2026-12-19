#include "../common/directories.hpp"
#include "matrix.hpp"
#include "cells.hpp"
#include "matrix_rows.hpp"
#include "multimappers.hpp"
#include "velocity.hpp"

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

template<class C>
void writeMatrix(const Path& dir,const SoloOptions& o,const Barcodes& cb,
                 FeatureRows rows,const C& columns,
                 const Selection* selected=nullptr) {
    krinon::star2711b::createRunDirectories(dir);
    auto features=openFile(dir/o.names[1]);
    features << rows.junction_table;
    for (const auto& g : rows.genes) {
        features << g.id << '\t' << (g.name.empty() ? g.id : g.name);
        if (o.field3!="-") features << '\t' << o.field3;
        features << '\n';
    }
    features.close();
    auto labels=openFile(dir/o.names[2]);
    const bool whitelist=!selected && cb.known();
    std::uint64_t entries=0,n=0;
    if (whitelist)
        for (std::uint64_t i=0;i<cb.size();++i) labels << cb.label(i) << '\n';
    for (std::size_t i=0;i<columns.size();++i) {
        if (selected && !selected->keep[i]) continue;
        const auto& c=columns[i];
        if (!whitelist) labels << cb.label(c.cell) << '\n';
        entries+=c.entries.size();
        ++n;
    }
    labels.close();
    const auto write=[&](const auto& filename,auto value) {
        auto out=openFile(dir/filename);
        out << "%%MatrixMarket matrix coordinate integer general\n%\n"
            << rows.size() << ' ' << (whitelist ? cb.size() : n) << ' ' << entries << '\n';
        MatrixRows rows_out(out);
        std::uint64_t index=0;
        for (std::size_t i=0;i<columns.size();++i) {
            if (selected && !selected->keep[i]) continue;
            const auto& c=columns[i];
            const auto col=whitelist ? c.cell+1 : ++index;
            for (std::size_t j=0;j<c.entries.size();++j)
                rows_out.add(c.entries[j].gene+1,col,value(c,j));
        }
        rows_out.flush();
        out.close();
    };
    if constexpr (std::is_same_v<typename C::value_type,VelocityColumn>) {
        constexpr std::array names{"spliced.mtx","unspliced.mtx","ambiguous.mtx"};
        for (unsigned k=0;k<3;++k) write(names[k],[k](const auto& c,auto j){return c.entries[j].count[k];});
    } else if (o.dedup_modes.size()>1) {
        for (unsigned k=0;k<(selected ? 1 : o.dedup_modes.size());++k) {
            const auto label=dedupNames[static_cast<unsigned>(o.dedup_modes[k])];
            const auto stride=o.dedup_modes.size()-1;
            write(std::string("umiDedup-")+label+".mtx",[k,stride](const auto& c,auto j) {
                return k ? c.other[j*stride+k-1] : c.entries[j].count;
            });
        }
    } else write(o.names[3],[](const auto& c,auto j){return c.entries[j].count;});
}

std::uint64_t median(std::vector<std::uint64_t>& nums) {
    if (nums.empty()) return 0;
    auto it=nums.begin()+nums.size()/2;
    std::nth_element(nums.begin(),it,nums.end());
    return *it;
}

void filtered(const Path& dir,std::string_view name,const SoloOptions& opt,const Barcodes& cb,
              FeatureRows rows,std::span<const Column> columns,
              std::uint64_t unique,std::ostream& out,std::vector<std::uint64_t>* kept) {
    const auto selected=selectCells(columns,rows.size(),opt.cells);
    const auto& totals=selected.totals;
    std::vector<std::uint64_t> reads,detected;
    std::vector<bool> seen(rows.size());
    auto sorted=openFile(dir/"UMIperCellSorted.txt");
    for (auto total : totals) if (total) sorted << total << '\n';
    sorted.close();

    std::uint64_t all_reads=0,all_umi=0,all_genes=0;
    if (!columns.empty()) writeMatrix(dir/"filtered",opt,cb,rows,columns,&selected);
    for (std::size_t i=0;i<columns.size();++i) {
        if (!selected.keep[i]) continue;
        const auto& col=columns[i];
        if (kept) kept->push_back(col.cell);
        reads.push_back(col.reads);
        std::uint64_t positive=0;
        for (const auto& x : col.entries) if (x.count) {
            seen[x.gene]=true;
            ++positive;
        }
        detected.push_back(positive);
        all_reads+=col.reads;
        all_umi+=col.total;
        all_genes+=positive;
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
std::ofstream reportFeature(const Path& dir,std::string_view name,const SoloOptions& opt,
                            const FeatureStats& stats,const BarcodeStats& bar,const QualityStats& q,
                            const StatsDelta& run) {
    writeStats(dir/"Features.stats",stats,{"noUnmapped","noNoFeature","MultiFeature",
        "subMultiFeatureMultiGenomic","noTooManyWLmatches","noMMtoWLwithoutExact",
        "yesWLmatch","yessubWLmatchExact","yessubWLmatch_UniqueFeature","yesCellBarcodes","yesUMIs"});
    const auto invalid=std::accumulate(bar.begin(),bar.begin()+Exact,stats[Unresolved]+stats[Unsupported]);
    auto out=openFile(dir/"Summary.csv");
    out << "Number of Reads," << run.reads
        << "\nReads With Valid Barcodes," << 1.0-double(invalid)/run.reads
        << "\nSequencing Saturation," << 1.0-double(stats[Umis])/stats[Unique];
    // String cell labels do not have a nucleotide quality histogram.
    if (opt.string_labels) out << "\nQ30 Bases in CB+UMI,-nan";
    else if (!opt.smart)
        out << "\nQ30 Bases in CB+UMI," << double(q.barcode_q30)/
            (opt.complex ? q.barcode_bases : run.reads*(opt.cb_len+opt.umi_len));
    out << "\nQ30 Bases in RNA read," << double(q.rna_q30)/q.rna_total
        << "\nReads Mapped to Genome: Unique+Multiple," << double(run.mapped_unique+run.mapped_multiple)/run.reads
        << "\nReads Mapped to Genome: Unique," << double(run.mapped_unique)/run.reads
        << "\nReads Mapped to " << name << ": Unique+Multiple " << name << ',';
    if (opt.distributions.empty()) out << "NoMulti";
    else out << double(stats[Matched])/run.reads;
    out << "\nReads Mapped to " << name << ": Unique " << name << ',' << double(stats[Unique])/run.reads << '\n';
    return out;
}
} // namespace

void writeBarcodeStats(const Path& path,const BarcodeStats& stats) {
    writeStats(path,stats,{"noNoAdapter","noNoUMI","noNoCB","noNinCB","noNinUMI","noUMIhomopolymer",
        "noNoWLmatch","noTooManyMM","noTooManyWLmatches","yesWLmatchExact",
        "yesOneWLmatchWithMM","yesMultWLmatchWithMM"});
}

void writeFeature(const Path& dir,std::string_view name,const SoloOptions& opt,const Barcodes& cb,
                  FeatureRows rows,std::vector<Column>& columns,
                  FeatureStats stats,const BarcodeStats& bar,const QualityStats& q,const StatsDelta& run,
                  std::vector<std::uint64_t>* kept) {
    std::sort(columns.begin(),columns.end(),[](const auto& a,const auto& b){return a.cell<b.cell;});
    for (const auto& col : columns) {
        stats[Matched]+=col.reads+(col.weighted ? col.weighted->reads : 0);
        stats[Unique]+=col.reads;
        stats[Umis]+=col.total;
        stats[Cells]+=!col.entries.empty();
    }
    writeMatrix(dir/"raw",opt,cb,rows,columns);
    if (name!="SJ" && !opt.distributions.empty())
        writeDistributions(dir/"raw",opt,columns,rows.size(),cb.size(),cb.known());
    auto out=reportFeature(dir,name,opt,stats,bar,q,run);
    if (name!="SJ" && opt.cells.mode!=CellFilter::None)
        filtered(dir,name,opt,cb,rows,columns,stats[Unique],out,kept);
    out.close();
}

void writeVelocity(const Path& dir,const SoloOptions& opt,const Barcodes& cb,std::span<const GeneInfo> genes,
                   std::vector<VelocityColumn>& columns,std::span<const std::uint64_t> kept,
                   const BarcodeStats& bar,const QualityStats& q,const StatsDelta& run) {
    std::sort(columns.begin(),columns.end(),[](const auto& a,const auto& b){return a.cell<b.cell;});
    FeatureStats stats{};
    Selection selected;
    for (const auto& col : columns) {
        stats[Cells]+=!col.entries.empty();
        for (const auto& x : col.entries) for (auto n : x.count) stats[Umis]+=n;
        selected.keep.push_back(std::binary_search(kept.begin(),kept.end(),col.cell));
    }
    writeMatrix(dir/"raw",opt,cb,{genes},columns);
    if (opt.cells.mode!=CellFilter::None && !columns.empty())
        writeMatrix(dir/"filtered",opt,cb,{genes},columns,&selected);
    reportFeature(dir,"Velocyto",opt,stats,bar,q,run).close();
}

} // namespace krinon::star2711b::solo
