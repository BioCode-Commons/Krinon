#include "umi.hpp"

#include <algorithm>
#include <bit>
#include <numeric>
#include <tuple>
#include <unordered_map>

namespace krinon::star2711b::solo {
namespace {

void compact(std::vector<Molecule>& observations) {
    std::sort(observations.begin(),observations.end(),[](auto a,auto b) {
        return std::tie(a.gene,a.umi)<std::tie(b.gene,b.umi);
    });
    std::size_t n=0;
    for (auto m : observations) {
        if (n && observations[n-1].gene==m.gene && observations[n-1].umi==m.umi)
            observations[n-1].reads+=m.reads;
        else observations[n++]=m;
    }
    observations.resize(n);
}

// Enumerate only pairs at Hamming distance one. Small groups fit in cache
// and need no hash table. For large groups there are at most 3L probes per UMI.
template<class Visit>
void neighbors(std::span<const Molecule> a,unsigned length,Visit visit) {
    if (a.size()<=64) {
        for (unsigned i=1;i<a.size();++i)
            for (unsigned j=0;j<i;++j) {
                const auto diff=a[i].umi^a[j].umi;
                if (std::has_single_bit((diff|(diff>>1))&0x55555555u)) visit(i,j);
            }
        return;
    }
    std::unordered_map<std::uint32_t,unsigned> ids;
    ids.reserve(a.size());
    for (unsigned i=0;i<a.size();++i) {
        for (unsigned k=0;k<2*length;k+=2)
            for (unsigned d=1;d<=3;++d) {
                auto it=ids.find(a[i].umi^(d<<k));
                if (it!=ids.end()) visit(i,it->second);
            }
        ids.emplace(a[i].umi,i);
    }
}

void correct(std::span<Molecule> a,const SoloOptions& opt,UmiCorrections* changes) {
    if (a.size()<2) return;
    std::vector<unsigned> parent(a.size());
    std::iota(parent.begin(),parent.end(),0);
    const auto root=[&](unsigned i) {
        while (parent[i]!=i) { parent[i]=parent[parent[i]]; i=parent[i]; }
        return i;
    };
    const auto better=[&](unsigned i,unsigned j) {
        if (a[i].reads!=a[j].reads) return a[i].reads>a[j].reads;
        // STAR breaks ties in the second sort order (swapped halves).
        if (changes && opt.dedup==UmiDedup::All) {
            const auto swap=[&](std::uint32_t u) {
                return ((u&((1u<<opt.umi_len)-1))<<opt.umi_len)|(u>>opt.umi_len);
            };
            return swap(a[i].umi)<swap(a[j].umi);
        }
        return opt.dedup==UmiDedup::CellRanger ? a[i].umi>a[j].umi : a[i].umi<a[j].umi;
    };
    neighbors(a,opt.umi_len,[&](unsigned i,unsigned j) {
        if (opt.dedup==UmiDedup::All) {
            i=root(i); j=root(j);
            if (i==j) return;
        }
        if (better(i,j)) std::swap(i,j);
        if (opt.dedup==UmiDedup::Directional || opt.dedup==UmiDedup::DirectionalTools) {
            const auto min_reads=2ull*a[i].reads-(opt.dedup==UmiDedup::DirectionalTools);
            if (a[j].reads<min_reads) return;
        }
        if (better(j,parent[i])) parent[i]=j;
    });
    // The CR rule takes a single step, while directional methods and
    // undirected connected components both use the ultimate representative.
    if (opt.dedup!=UmiDedup::CellRanger)
        for (unsigned i=0;i<a.size();++i) parent[i]=root(i);
    for (auto& p : parent) p=a[p].umi;
    for (unsigned i=0;i<a.size();++i) {
        if (changes && a[i].umi!=parent[i])
            changes->emplace((std::uint64_t(a[i].gene)<<32)|a[i].umi,parent[i]);
        a[i].umi=parent[i];
    }
}

struct Evidence {
    std::uint32_t highest=0, gene=0, genes=0;
    bool tied=false;
    void add(Molecule m) {
        ++genes;
        if (m.reads>highest) { highest=m.reads; gene=m.gene; tied=false; }
        else if (m.reads==highest) tied=true;
    }
};

} // namespace

Column countMolecules(std::uint64_t cell,std::vector<Molecule>& a,const SoloOptions& opt,UmiCorrections* changes) {
    Column result{cell};
    for (auto m : a) result.reads+=m.reads;
    compact(a);
    std::unordered_map<std::uint32_t,Evidence> raw;
    std::unordered_map<std::uint64_t,std::uint32_t> support;
    const auto pairKey=[](Molecule m) { return (std::uint64_t(m.gene)<<32)|m.umi; };
    // In STAR 2.7.11b MultiGeneUMI_All builds a map but the subsequent
    // filtering loop only tests MultiGeneUMI. Preserve its observable counts.
    if ((opt.filtering==UmiFilter::MultiGene || opt.filtering==UmiFilter::CellRanger)
        && opt.dedup!=UmiDedup::None) {
        for (auto m : a) raw[m.umi].add(m);
        if (opt.filtering==UmiFilter::CellRanger) {
            for (auto m : a) support.emplace(pairKey(m),m.reads);
        } else {
            std::erase_if(a,[&](auto m) {
                const auto& e=raw.at(m.umi);
                return e.genes>1 && (e.highest==1 || m.reads<e.highest);
            });
        }
    }
    if (opt.dedup!=UmiDedup::Exact && opt.dedup!=UmiDedup::None) {
        for (std::size_t i=0,j=0;i<a.size();i=j) {
            while (j<a.size() && a[j].gene==a[i].gene) ++j;
            correct(std::span(a).subspan(i,j-i),opt,changes);
        }
        compact(a);
    }
    if (opt.filtering==UmiFilter::CellRanger) {
        std::unordered_map<std::uint32_t,Evidence> corrected;
        for (auto m : a) corrected[m.umi].add(m);
        std::erase_if(a,[&](auto m) {
            const auto& e=corrected.at(m.umi);
            const auto& before=raw.at(m.umi);
            return e.tied || e.gene!=m.gene || support.at(pairKey(m))<before.highest;
        });
    }
    for (auto m : a) {
        if (result.entries.empty() || result.entries.back().gene!=m.gene)
            result.entries.push_back({m.gene,0});
        const unsigned n=opt.dedup==UmiDedup::None ? m.reads : 1;
        result.entries.back().count+=n;
        result.total+=n;
    }
    return result;
}

} // namespace krinon::star2711b::solo
