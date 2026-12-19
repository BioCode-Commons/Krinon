#include "transcript_3p.hpp"
#include "../common/directories.hpp"

#include <cmath>
#include <fstream>
#include <map>
#include <numeric>
#include <tuple>

namespace krinon::star2711b::solo {
namespace {
using Id=std::uint32_t;
struct Weight { Id transcript; double value; };
using Molecule=std::vector<Weight>;

// Smooth a 101-position window, then stop at the first local minimum
// beyond 1000 bases, with the same left-edge convention as STAR.
std::vector<double> distribution(std::span<const std::uint64_t> counts) {
    std::vector<std::uint64_t> prefix(counts.size()+1);
    std::partial_sum(counts.begin(),counts.end(),prefix.begin()+1);
    std::vector<double> result(counts.size());
    for (std::size_t i=0;i+51<counts.size();++i) {
        const auto sum=prefix[i+51]-prefix[i<50 ? 0 : i-50];
        result[i]=double(sum)/std::min<std::size_t>(101,i+50);
    }
    std::size_t end=1000;
    while (end+1<result.size() && result[end+1]>result[end]) ++end;
    while (end+1<result.size() && result[end+1]<result[end]) ++end;
    result.resize(end);
    const double total=std::accumulate(result.begin(),result.end(),0.0);
    if (total) for (auto& p:result) p/=total;
    return result;
}

struct Cluster {
    std::unordered_map<Id,std::uint64_t> unique;
    std::vector<Molecule> ambiguous;
    void accept(Molecule& hits) {
        if (hits.empty()) return;
        if (hits.size()==1) {
            ++unique[hits.front().transcript];
            return;
        }
        // Scale by the largest log likelihood before exponentiation.
        double peak=hits.front().value;
        for (const auto& x:hits) peak=std::max(peak,x.value);
        for (auto& x:hits) x.value=std::isfinite(peak) ? std::exp(x.value-peak) : 1;
        ambiguous.push_back(std::move(hits));
    }
    Molecule estimate(std::span<const double> factor) const {
        // Dense iteration state lives only for the current cluster. Keep
        // the sparse list of ambiguous molecules and skip unobserved rows.
        double total=ambiguous.size();
        std::vector<double> fixed(factor.size()),current(factor.size());
        for (auto [tr,count]:unique) {
            total+=count;
            fixed[tr]=current[tr]=count;
        }
        for (const auto& hits:ambiguous)
            for (const auto& x:hits) current[x.transcript]+=1.0/hits.size();
        std::vector<Id> active;
        for (Id i=0;i<current.size();++i) if (current[i]) active.push_back(i);
        std::vector<double> next(current.size());
        std::vector<bool> done(current.size());
        std::vector<const Molecule*> unresolved;
        for (const auto& hits:ambiguous) unresolved.push_back(&hits);
        for (unsigned iter=0;iter<10000 && !unresolved.empty();++iter) {
            for (auto i:active) next[i]=fixed[i];
            for (const auto* group:unresolved) {
                const auto& hits=*group;
                double denom=0;
                for (const auto& x:hits) denom+=x.value*current[x.transcript];
                if (!denom) continue;
                for (const auto& x:hits)
                    if (!done[x.transcript]) next[x.transcript]+=x.value*current[x.transcript]/denom;
            }
            double largest=0;
            for (auto i:active) if (!done[i] && current[i]>0) {
                const double change=std::abs(next[i]-current[i])/current[i];
                largest=std::max(largest,change);
                if (change<1e-6 || next[i]<1e-8*total) {
                    done[i]=true;
                    fixed[i]=change<1e-6 ? next[i] : 0;
                }
            }
            // At the iteration limit STAR has swapped the output buffer
            // back to the previous estimate. A converged run uses the new one.
            if (iter==9999 && largest>=1e-5) break;
            current.swap(next);
            if (largest<1e-5) break;
            if (iter%16==0) {
                std::erase_if(unresolved,[&](const auto* hits) {
                    return std::all_of(hits->begin(),hits->end(),[&](const auto& x){return done[x.transcript];});
                });
                // Thresholded rows contribute their last nonzero value to
                // the next denominator. Drop them only after that iteration.
                std::erase_if(active,[&](Id i) {
                    if (!done[i] || current[i]!=fixed[i]) return false;
                    next[i]=fixed[i];
                    return true;
                });
            }
        }
        active.clear();
        for (Id i=0;i<current.size();++i) if (current[i]) active.push_back(i);
        double sum=0;
        for (auto i:active) sum+=(current[i]*=std::exp(factor[i]));
        Molecule result;
        if (sum>0) for (auto i:active)
            if (current[i]>0) result.push_back({i,current[i]*(total/sum)});
        return result;
    }
};
} // namespace

Transcript3p::Transcript3p(const std::filesystem::path& path,const Barcodes& barcodes)
    :clusters_(barcodes.size()) {
    std::ifstream in(path);
    if (!in) throw std::invalid_argument("cannot open --soloClusterCBfile");
    std::unordered_map<std::string,Id> lookup;
    std::string cell;
    while (in>>cell) {
        std::int64_t cluster=0;
        if (!(in>>cluster) || cluster<1 || cluster>UINT32_MAX)
            throw std::invalid_argument("invalid cluster number in --soloClusterCBfile");
        lookup[cell]=Id(cluster);
    }
    if (!in.eof()) throw std::runtime_error("error reading --soloClusterCBfile");
    bool matched=false;
    for (Id id=0;id<clusters_.size();++id) {
        const auto it=lookup.find(barcodes.label(id));
        if (it==lookup.end()) continue;
        clusters_[id]=it->second;
        matched=true;
    }
    if (!matched) throw std::invalid_argument("no cell clusters match the whitelist");
}

int Transcript3p::observe(const TranscriptIndex& index,const Match& m,std::uint64_t ordinal,
                          std::span<const SamRecord> records,unsigned strand) {
    TranscriptEnds ends{strand,{}};
    auto gene=index.scan(records,nullptr,nullptr,&ends).gene[strand];
    if (ends.hits.size()==1 && ends.hits.front().distance<histogram_.size())
        increment(histogram_[ends.hits.front().distance]);
    if (m.status==Multiple || !clusters_.at(m.cell)) return gene;
    auto& group=groups_[partitionIndex(m.cell)];
    const auto molecule=(m.cell<<32)|m.umi;
    for (const auto& hit:ends.hits) if (hit.distance<histogram_.size())
        group.push({molecule,ordinal,hit.transcript,hit.distance});
    return gene;
}

void Transcript3p::write(const std::filesystem::path& dir,const SoloOptions& opt,
                         const TranscriptIndex& index,const GeneIndex& genes) {
    createRunDirectories(dir);
    auto density=distribution(histogram_);
    std::ofstream dist(dir/"transcriptEndDistanceDistribution.txt");
    for (auto v:density) dist << v << '\n';
    dist.close();
    std::vector<double> cumulative(density.size());
    std::partial_sum(density.begin(),density.end(),cumulative.begin());
    std::vector<double> factor;
    std::ofstream features(dir/"features.tsv");
    for (const auto& t:index.entries()) {
        const auto mass=t.length<cumulative.size() && t.length ? cumulative[t.length-1] : 1;
        factor.push_back(mass>0 ? -std::log(mass) : 0);
        features << t.name << '\t' << t.length << '\t' << genes.genes()[t.gene].name << '\n';
    }
    features.close();
    for (auto& p:density) p=std::log(p);
    std::map<Id,Cluster> clusters;
    Molecule shared;
    for (auto& group:groups_) {
        auto rows=group.take();
        std::sort(rows.begin(),rows.end(),[](const auto& a,const auto& b) {
            return std::tie(a.molecule,a.read,a.transcript)<std::tie(b.molecule,b.read,b.transcript);
        });
        for (std::size_t i=0;i<rows.size();) {
            const auto key=rows[i].molecule;
            shared.clear();
            bool first=true;
            // Intersect sorted transcript IDs across reads of the same
            // molecule. Distances outside the fitted curve carry no evidence.
            while (i<rows.size() && rows[i].molecule==key) {
                const auto read=rows[i].read;
                std::size_t cursor=0,kept=0;
                bool valid=false;
                do {
                    const auto& x=rows[i++];
                    if (x.distance>=density.size()) continue;
                    valid=true;
                    const auto ll=density[x.distance]+factor[x.transcript];
                    if (first) shared.push_back({x.transcript,ll});
                    else {
                        while (cursor<shared.size() && shared[cursor].transcript<x.transcript) ++cursor;
                        if (cursor<shared.size() && shared[cursor].transcript==x.transcript)
                            shared[kept++]={x.transcript,shared[cursor++].value+ll};
                    }
                } while (i<rows.size() && rows[i].molecule==key && rows[i].read==read);
                if (valid && !first) shared.resize(kept);
                first&=!valid;
            }
            if (!shared.empty()) clusters[clusters_[key>>32]].accept(shared);
        }
    }
    std::map<Id,Molecule> columns;
    std::uint64_t count=0;
    for (auto& [id,cluster]:clusters) {
        auto& values=columns[id];
        values=cluster.estimate(factor);
        count+=values.size();
        cluster={};
    }
    std::ofstream matrix(dir/opt.names[3]);
    matrix << "%%MatrixMarket matrix coordinate real general\n%\n" << factor.size() << ' '
           << *std::max_element(clusters_.begin(),clusters_.end()) << ' ' << count << '\n';
    for (const auto& [id,column]:columns)
        for (const auto& x:column) matrix << x.transcript+1 << ' ' << id << ' ' << x.value << '\n';
    matrix.close();
    if (!matrix || !dist || !features) throw std::runtime_error("cannot write Transcript3p results");
}

} // namespace krinon::star2711b::solo
