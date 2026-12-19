#include "multimappers.hpp"

#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace krinon::star2711b::solo {
namespace {

using Id=std::uint32_t;
using Counts=std::vector<double>;

// Store intersections contiguously so every EM iteration visits the same
// short lists without hashing gene IDs or allocating per-molecule vectors.
struct Evidence {
    std::vector<Id> genes;
    std::vector<std::size_t> ends;
    template<class F>
    void each(F visit) const {
        std::size_t start=0;
        for (auto end : ends) {
            visit(std::span(genes).subspan(start,end-start));
            start=end;
        }
    }
    void proportional(const Counts& prior,Counts& out) const {
        each([&](auto group) {
            double norm=0;
            for (Id gene : group) norm+=prior[gene];
            if (norm>0) {
                const auto inverse=1.0/norm;
                for (Id gene : group) out[gene]+=prior[gene]*inverse;
            } else {
                for (Id gene : group) out[gene]+=1.0/group.size();
            }
        });
    }
};

void estimate(const Evidence& groups,const Counts& uniform,const Counts& unique,
              Distribution mode,Counts& out,Counts& prior) {
    out.assign(unique.size(),0);
    if (mode==Distribution::PropUnique) {
        groups.proportional(unique,out);
        return;
    }
    prior.resize(unique.size());
    for (std::size_t i=0;i<prior.size();++i) prior[i]=unique[i]+uniform[i];
    if (mode==Distribution::Rescue) {
        groups.proportional(prior,out);
        return;
    }
    // STAR uses the clamped previous iterate for its absolute stopping test.
    for (unsigned iteration=0;;++iteration) {
        out=unique;
        for (auto& x : prior) if (x<0.01) x=0;
        groups.proportional(prior,out);
        double delta=0;
        for (std::size_t i=0;i<prior.size();++i) delta=std::max(delta,std::abs(out[i]-prior[i]));
        if (delta<0.01 || iteration==100) break;
        prior.swap(out);
    }
    for (std::size_t i=0;i<prior.size();++i) out[i]-=unique[i];
}

std::size_t modes(const SoloOptions& opt) {
    return std::max<std::size_t>(1,opt.dedup_modes.size());
}
Id uniqueCount(const Column& cell,std::size_t i,std::size_t d,std::size_t n) {
    return d ? cell.other[i*(n-1)+d-1] : cell.entries[i].count;
}

} // namespace

int MultiGenes::intern(Candidates genes) {
    std::sort(genes.begin(),genes.end());
    genes.erase(std::unique(genes.begin(),genes.end()),genes.end());
    if (genes.size()<2) throw std::logic_error("missing multigene candidates");
    std::uint32_t hash=0;
    for (auto id : genes) hash=hash*16777619u+id;
    const int bucket=hash%shards;
    auto& part=data_[bucket];
    std::lock_guard lock(part.mutex);
    const auto next=part.by_id.size()*shards+bucket+3;
    if (next>std::numeric_limits<int>::max()) throw std::length_error("too many distinct gene sets");
    auto [it,inserted]=part.sets.try_emplace(std::move(genes),-int(next));
    if (inserted) part.by_id.push_back(&it->first);
    return it->second;
}

const MultiGenes::Candidates& MultiGenes::lookup(int set) const {
    const int id=-set-3;
    return *data_[id%shards].by_id[id/shards];
}

void MultiGenes::distribute(Column& cell,std::vector<MultiRead>& reads,std::vector<Id>& excluded,
                            const SoloOptions& opt) const {
    cell.weighted=std::make_unique<WeightedCounts>();
    auto& counts=*cell.weighted;
    counts.reads=reads.size();
    std::sort(reads.begin(),reads.end(),[](auto a,auto b){return a.umi<b.umi;});
    std::sort(excluded.begin(),excluded.end());
    Evidence groups;
    Candidates intersection,next;
    auto skip=excluded.begin();
    for (std::size_t i=0,j=0;i<reads.size();i=j) {
        const auto umi=reads[i].umi;
        while (j<reads.size() && reads[j].umi==umi) ++j;
        while (skip!=excluded.end() && *skip<umi) ++skip;
        if (skip!=excluded.end() && *skip==umi) continue;
        intersection=lookup(reads[i].set);
        for (auto k=i+1;k<j && !intersection.empty();++k) {
            if (reads[k].set==reads[i].set) continue;
            const auto& other=lookup(reads[k].set);
            next.clear();
            std::set_intersection(intersection.begin(),intersection.end(),other.begin(),other.end(),
                                  std::back_inserter(next));
            intersection.swap(next);
        }
        if (intersection.empty()) continue;
        groups.genes.insert(groups.genes.end(),intersection.rbegin(),intersection.rend());
        groups.ends.push_back(groups.genes.size());
    }
    if (groups.genes.empty()) return;
    auto& ids=counts.genes;
    ids=groups.genes;
    std::sort(ids.begin(),ids.end());
    ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
    for (auto& x : groups.genes) x=std::lower_bound(ids.begin(),ids.end(),x)-ids.begin();
    Counts uniform(ids.size()),unique(ids.size()),out,prior;
    groups.each([&](auto group){for (auto x : group) uniform[x]+=1.0/group.size();});
    const auto n=modes(opt);
    const auto stride=n*opt.distributions.size();
    counts.weights.resize(ids.size()*stride);
    for (std::size_t d=0;d<n;++d) {
        for (std::size_t i=0,j=0;i<ids.size();++i) {
            while (j<cell.entries.size() && cell.entries[j].gene<ids[i]) ++j;
            if (j<cell.entries.size() && cell.entries[j].gene==ids[i]) unique[i]=uniqueCount(cell,j,d,n);
        }
        for (std::size_t k=0;k<opt.distributions.size();++k) {
            const auto mode=opt.distributions[k];
            if (mode!=Distribution::Uniform) estimate(groups,uniform,unique,mode,out,prior);
            const auto& weights=mode==Distribution::Uniform ? uniform : out;
            for (std::size_t i=0;i<ids.size();++i) counts.weights[i*stride+k*n+d]=weights[i];
        }
    }
}

void writeDistributions(const std::filesystem::path& dir,const SoloOptions& opt,
                        std::span<const Column> cells,std::size_t genes,std::size_t barcodes,bool whitelist) {
    const auto n=modes(opt),stride=n*opt.distributions.size();
    const WeightedCounts empty;
    // Merge sparse rows directly on output. All modes share the union,
    // including rows where the weighted contribution becomes zero.
    std::uint64_t rows=0;
    for (const auto& c : cells) {
        rows+=c.entries.size();
        if (!c.weighted) continue;
        auto pos=c.entries.begin();
        for (auto gene : c.weighted->genes) {
            while (pos!=c.entries.end() && pos->gene<gene) ++pos;
            rows+=pos==c.entries.end() || pos->gene!=gene;
        }
    }
    for (std::size_t k=0;k<opt.distributions.size();++k) {
        for (std::size_t d=0;d<n;++d) {
            std::string file="UniqueAndMult-";
            file+=distributionNames[static_cast<unsigned>(opt.distributions[k])];
            if (n>1) {
                file+="_umiDedup-";
                file+=dedupNames[static_cast<unsigned>(opt.dedup_modes[d])];
            }
            std::ofstream out(dir/(file+".mtx"));
            out.exceptions(std::ios::badbit|std::ios::failbit);
            out << "%%MatrixMarket matrix coordinate real general\n%\n"
                << genes << ' ' << (whitelist ? barcodes : cells.size()) << ' ' << rows << '\n';
            std::size_t index=0;
            for (const auto& c : cells) {
                const auto col=whitelist ? c.cell+1 : ++index;
                const auto& m=c.weighted ? *c.weighted : empty;
                std::size_t i=0,j=0;
                while (i<c.entries.size() || j<m.genes.size()) {
                    auto a=i<c.entries.size() ? c.entries[i].gene : UINT32_MAX;
                    auto b=j<m.genes.size() ? m.genes[j] : UINT32_MAX;
                    out << std::min(a,b)+1 << ' ' << col << ' ';
                    if (a<b) out << uniqueCount(c,i++,d,n);
                    else {
                        double value=m.weights[j++*stride+k*n+d];
                        if (a==b) value+=uniqueCount(c,i++,d,n);
                        out << value;
                    }
                    out << '\n';
                }
            }
            out.close();
        }
    }
}

} // namespace krinon::star2711b::solo
