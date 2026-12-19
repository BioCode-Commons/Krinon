#include "../common/directories.hpp"
#include "cells.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace krinon::star2711b::solo {

void filterMatrix(const std::filesystem::path& input,const std::string& output,const SoloOptions& o) {
    struct Item { std::uint32_t gene,cell,count; };
    std::ifstream file(input/o.names[3]);
    while (file.peek()=='%') file.ignore(std::numeric_limits<std::streamsize>::max(),'\n');
    std::uint32_t genes,ncells;
    std::uint64_t n;
    if (!(file>>genes>>ncells>>n) || !genes || !ncells || !n)
        throw std::runtime_error("invalid or empty count matrix");
    std::vector<Item> items;
    for (std::uint64_t i=0;i<n;++i) {
        double count;
        Item x;
        if (!(file>>x.gene>>x.cell>>count) || !std::isfinite(count) || count<0 || count>UINT32_MAX ||
            !x.gene || !x.cell || x.gene>genes || x.cell>ncells)
            throw std::runtime_error("invalid matrix entry");
        x.count=std::llround(count);
        items.push_back(x);
    }
    if ((file>>std::ws).peek()!=EOF) throw std::runtime_error("too many matrix entries");
    const auto less=[](const auto& x,const auto& y) {return std::tie(x.cell,x.gene)<std::tie(y.cell,y.gene);};
    if (!std::is_sorted(items.begin(),items.end(),less)) std::sort(items.begin(),items.end(),less);
    std::vector<Column> columns;
    for (const auto& x : items) {
        if (columns.empty() || x.cell!=columns.back().cell+1) columns.push_back(Column{x.cell-1});
        auto& col=columns.back();
        col.entries.push_back({x.gene-1,x.count});
        col.total+=x.count;
    }
    std::vector<Item>().swap(items);
    std::ifstream bcs(input/o.names[2]),features(input/o.names[1]);
    std::vector<std::string> labels;
    std::string line;
    while (std::getline(bcs,line)) labels.push_back(line);
    if (!features || labels.size()!=ncells) throw std::runtime_error("missing features or inconsistent barcode list");
    auto chosen=selectCells(columns,genes,o.cells);
    const auto destination=[&](unsigned i){return std::filesystem::path(output+o.names[i]);};
    for (unsigned i=1;i<4;++i) {
        const auto path=destination(i);
        if (!path.parent_path().empty()) krinon::star2711b::createRunDirectories(path.parent_path());
        for (unsigned j=1;j<4;++j) {
            if (std::filesystem::exists(path) && std::filesystem::equivalent(path,input/o.names[j]))
                throw std::runtime_error("filtered output would overwrite the raw matrix");
        }
    }
    std::ofstream names(destination(1)),barcodes(destination(2)),matrix(destination(3));
    for (auto stream : {&names,&barcodes,&matrix}) stream->exceptions(std::ios::failbit|std::ios::badbit);
    names<<features.rdbuf();
    std::uint64_t cells=0,entries=0;
    for (std::size_t i=0;i<columns.size();++i) if (chosen.keep[i]) {
        barcodes << labels[columns[i].cell] << '\n';
        ++cells;
        entries+=columns[i].entries.size();
    }
    matrix << "%%MatrixMarket matrix coordinate integer general\n%\n"
           << genes << ' ' << cells << ' ' << entries << '\n';
    std::size_t j=0;
    for (std::size_t i=0;i<columns.size();++i) if (chosen.keep[i]) {
        ++j;
        for (auto e : columns[i].entries) matrix << e.gene+1 << ' ' << j << ' ' << e.count << '\n';
    }
    names.close();
    barcodes.close();
    matrix.close();
}

} // namespace krinon::star2711b::solo
