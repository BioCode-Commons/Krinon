#include "../common/directories.hpp"
#include "cells.hpp"
#include "matrix_rows.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <tuple>

namespace krinon::star2711b::solo {

namespace {

// The usual STARsolo file contains ordered, space-separated integer triples.
// Parse complete rows directly into their final sparse columns. Other Matrix
// Market layouts (including real entries) use the general loader below.
std::optional<std::vector<Column>> orderedColumns(std::ifstream& file,std::uint32_t genes,
                                                  std::uint32_t ncells,std::uint64_t n) {
    if (file.get()!='\n') return {};
    std::vector<Column> columns;
    std::vector<char> buffer(256*1024);
    std::size_t carry=0;
    std::uint64_t seen=0;
    for (;;) {
        file.read(buffer.data()+carry,buffer.size()-carry);
        if (file.bad()) throw std::runtime_error("cannot read count matrix");
        const auto* p=buffer.data();
        const auto* end=p+carry+file.gcount();
        const auto* stop=end;
        while (stop!=p && stop[-1]!='\n') --stop;
        if (stop==p && end!=p) return {};
        while (p<stop) {
            std::uint32_t gene,cell,count;
            const auto number=[&](std::uint32_t& x,char sep) {
                const auto [next,ec]=std::from_chars(p,stop,x);
                if (ec!=std::errc{} || next==stop || *next!=sep) return false;
                p=next+1;
                return true;
            };
            if (!number(gene,' ') || !number(cell,' ') || !number(count,'\n')) return {};
            if (!gene || gene>genes || !cell || cell>ncells || ++seen>n)
                throw std::runtime_error("invalid matrix entry");
            if (columns.empty() || columns.back().cell!=cell-1) {
                if (!columns.empty() && columns.back().cell>cell-1) return {};
                columns.push_back(Column{cell-1});
                columns.back().entries.reserve(std::min<std::uint64_t>(n/ncells,65536));
            }
            auto& c=columns.back();
            if (!c.entries.empty() && c.entries.back().gene>gene-1) return {};
            c.entries.push_back({gene-1,count});
            c.total+=count;
        }
        carry=end-stop;
        if (file.eof()) {
            if (carry) return {};
            break;
        }
        if (carry) std::memmove(buffer.data(),stop,carry);
    }
    if (seen!=n) throw std::runtime_error("incomplete count matrix");
    return columns;
}

std::vector<Column> loadColumns(std::ifstream& file,std::uint32_t genes,
                                std::uint32_t ncells,std::uint64_t n) {
    const auto start=file.tellg();
    if (start!=std::streampos(-1)) {
        if (auto columns=orderedColumns(file,genes,ncells,n)) return std::move(*columns);
        file.clear();
        file.seekg(start);
    }
    struct Item { std::uint32_t gene,cell,count; };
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
    return columns;
}

} // namespace

void filterMatrix(const std::filesystem::path& input,const std::string& output,const SoloOptions& o) {
    std::ifstream file(input/o.names[3]);
    while (file.peek()=='%') file.ignore(std::numeric_limits<std::streamsize>::max(),'\n');
    std::uint32_t genes,ncells;
    std::uint64_t n;
    if (!(file>>genes>>ncells>>n) || !genes || !ncells || !n)
        throw std::runtime_error("invalid or empty count matrix");
    auto columns=loadColumns(file,genes,ncells,n);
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
    MatrixRows rows(matrix);
    std::size_t j=0;
    for (std::size_t i=0;i<columns.size();++i) if (chosen.keep[i]) {
        ++j;
        for (auto e : columns[i].entries) rows.add(e.gene+1,j,e.count);
    }
    rows.flush();
    names.close();
    barcodes.close();
    matrix.close();
}

} // namespace krinon::star2711b::solo
