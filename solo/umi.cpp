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

template<class Enumerate>
unsigned correct(std::span<Molecule> a,UmiDedup mode,unsigned length,Enumerate pairs,
                 UmiCorrections* changes,bool update) {
    if (a.size()<2) return a.size();
    std::vector<unsigned> parent(a.size());
    std::iota(parent.begin(),parent.end(),0);
    const auto root=[&](unsigned i) {
        while (parent[i]!=i) { parent[i]=parent[parent[i]]; i=parent[i]; }
        return i;
    };
    const auto better=[&](unsigned i,unsigned j) {
        if (a[i].reads!=a[j].reads) return a[i].reads>a[j].reads;
        // STAR breaks ties in the second sort order (swapped halves).
        if (changes && mode==UmiDedup::All) {
            const auto swap=[&](std::uint32_t u) {
                return ((u&((1u<<length)-1))<<length)|(u>>length);
            };
            return swap(a[i].umi)<swap(a[j].umi);
        }
        return mode==UmiDedup::CellRanger ? a[i].umi>a[j].umi : a[i].umi<a[j].umi;
    };
    pairs([&](unsigned i,unsigned j) {
        if (mode==UmiDedup::All) {
            i=root(i); j=root(j);
            if (i==j) return;
        }
        if (better(i,j)) std::swap(i,j);
        if (mode==UmiDedup::Directional || mode==UmiDedup::DirectionalTools) {
            const auto min_reads=2ull*a[i].reads-(mode==UmiDedup::DirectionalTools);
            if (a[j].reads<min_reads) return;
        }
        if (better(j,parent[i])) parent[i]=j;
    });
    // The CR rule takes a single step, while directional methods and
    // undirected connected components both use the ultimate representative.
    unsigned count=0;
    if (mode==UmiDedup::CellRanger) {
        std::vector<bool> seen(a.size());
        for (auto p : parent) if (!seen[p]) { seen[p]=true; ++count; }
    } else {
        for (unsigned i=0;i<a.size();++i) {
            if (parent[i]==i) ++count;
            else if (changes || update) parent[i]=root(i);
        }
    }
    if (changes || update) {
        for (auto& p : parent) p=a[p].umi;
        for (unsigned i=0;i<a.size();++i) {
            if (changes && a[i].umi!=parent[i])
                changes->emplace((std::uint64_t(a[i].gene)<<32)|a[i].umi,parent[i]);
            if (update) a[i].umi=parent[i];
        }
    }
    return count;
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

// Each gene shares one sorted, exact UMI histogram across all modes.
// Only materialize neighbor pairs when another mode will reuse them.
void countModes(std::span<Molecule> a,const SoloOptions& opt,UmiCorrections* changes,Column& result) {
    const auto modes=opt.dedup_modes.empty() ? std::span(&opt.dedup,1) : std::span(opt.dedup_modes);
    const auto oneMismatch=[](auto mode){return mode!=UmiDedup::None && mode!=UmiDedup::Exact;};
    const bool share=std::count_if(modes.begin(),modes.end(),oneMismatch)>1;
    std::unordered_map<std::uint32_t,Evidence> raw;
    if (opt.filtering==UmiFilter::MultiGene)
        for (auto m : a) raw[m.umi].add(m);
    std::vector<std::pair<unsigned,unsigned>> pairs;
    for (std::size_t i=0,j=0;i<a.size();i=j) {
        const auto gene=a[i].gene;
        unsigned reads=0;
        auto end=i;
        while (j<a.size() && a[j].gene==gene) {
            const auto m=a[j++];
            reads+=m.reads;
            if (!raw.empty()) {
                const auto& e=raw.at(m.umi);
                if (e.genes>1 && (e.highest==1 || m.reads<e.highest)) continue;
            }
            a[end++]=m;
        }
        auto group=a.subspan(i,end-i);
        if (share) {
            pairs.clear();
            neighbors(group,opt.umi_len,[&](unsigned x,unsigned y){pairs.emplace_back(x,y);});
        }
        std::array<std::uint32_t,dedupNames.size()> counts{};
        bool any=false;
        for (std::size_t k=0;k<modes.size();++k) {
            const auto mode=modes[k];
            auto& n=counts[k];
            if (mode==UmiDedup::None) n=reads;
            else if (mode==UmiDedup::Exact || group.size()<2 || (share && pairs.empty())) n=group.size();
            else n=correct(group,mode,opt.umi_len,[&](auto visit) {
                if (share) { for (auto [x,y] : pairs) visit(x,y); }
                else neighbors(group,opt.umi_len,visit);
            },k ? nullptr : changes,false);
            any|=n!=0;
        }
        if (!any) continue;
        result.entries.push_back({gene,counts[0]});
        result.total+=counts[0];
        if (modes.size()>1)
            result.other.insert(result.other.end(),counts.begin()+1,counts.begin()+modes.size());
    }
}
} // namespace

Column countMolecules(std::uint64_t cell,std::vector<Molecule>& a,const SoloOptions& opt,
                      UmiCorrections* changes,std::vector<std::uint32_t>* excluded) {
    Column result{cell};
    for (auto m : a) result.reads+=m.reads;
    compact(a);
    if (opt.filtering!=UmiFilter::CellRanger) {
        if (excluded && opt.filtering!=UmiFilter::None)
            for (auto m : a) excluded->push_back(m.umi);
        countModes(a,opt,changes,result);
        return result;
    }
    // MultiGeneUMI_CR requires one-step corrected identities, not just counts.
    std::unordered_map<std::uint32_t,Evidence> raw,corrected;
    std::unordered_map<std::uint64_t,std::uint32_t> support;
    const auto pairKey=[](Molecule m) { return (std::uint64_t(m.gene)<<32)|m.umi; };
    for (auto m : a) {
        raw[m.umi].add(m);
        support.emplace(pairKey(m),m.reads);
    }
    for (std::size_t i=0,j=0;i<a.size();i=j) {
        while (j<a.size() && a[j].gene==a[i].gene) ++j;
        auto group=std::span(a).subspan(i,j-i);
        correct(group,opt.dedup,opt.umi_len,[&](auto visit) {
            neighbors(group,opt.umi_len,visit);
        },changes,true);
    }
    compact(a);
    for (auto m : a) {
        corrected[m.umi].add(m);
        if (excluded) excluded->push_back(m.umi);
    }
    std::erase_if(a,[&](auto m) {
        const auto& e=corrected.at(m.umi);
        const auto& before=raw.at(m.umi);
        return e.tied || e.gene!=m.gene || support.at(pairKey(m))<before.highest;
    });
    for (auto m : a) {
        if (result.entries.empty() || result.entries.back().gene!=m.gene)
            result.entries.push_back({m.gene,0});
        ++result.entries.back().count;
        ++result.total;
    }
    return result;
}

} // namespace krinon::star2711b::solo
