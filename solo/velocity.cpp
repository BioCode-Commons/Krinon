#include "velocity.hpp"

#include <algorithm>
#include <stdexcept>

namespace krinon::star2711b::solo {

std::size_t Velocity::Hash::operator()(const Model& model) const {
    std::size_t hash=0;
    for (auto x : model) hash=hash*1000003+x.transcript*37+x.evidence;
    return hash;
}

std::uint32_t Velocity::classify(const TranscriptIndex& index,std::span<const SamRecord> records,
                                 unsigned strand,bool projected_pair) {
    Model model;
    index.velocity(records,strand,projected_pair,model);
    if (model.empty()) return 0;
    const auto bucket=Hash{}(model)%shard_count;
    auto& shard=shards_[bucket];
    std::lock_guard lock(shard.mutex);
    if (auto i=shard.ids.find(model);i!=shard.ids.end()) return i->second;
    if (shard.models.size()>=UINT32_MAX/shard_count)
        throw std::length_error("too many velocity transcript sets");
    const auto id=std::uint32_t(shard.models.size()*shard_count+bucket+1);
    auto it=shard.ids.emplace(std::move(model),id).first;
    shard.models.push_back(&it->first);
    return id;
}

const Velocity::Model& Velocity::get(std::uint32_t id) const {
    --id;
    return *shards_[id%shard_count].models[id/shard_count];
}

VelocityColumn Velocity::collapse(std::uint64_t cell,std::vector<VelocityRead>& reads,
                                  const TranscriptIndex& index) const {
    using V=VelocityMatch;
    std::sort(reads.begin(),reads.end(),[](auto a,auto b){return a.umi<b.umi;});
    VelocityColumn column{cell};
    Model common;
    std::unordered_map<std::uint32_t,std::array<std::uint32_t,3>> counts;
    for (std::size_t i=0,j=0;i<reads.size();i=j) {
        while (j<reads.size() && reads[j].umi==reads[i].umi) ++j;
        if (reads[i].umi==UINT32_MAX) continue;
        const auto& first=get(reads[i].model);
        // Singletons can use the stored model directly. Otherwise intersect
        // transcript IDs and combine exon/intron evidence in place.
        if (j>i+1) {
            common=first;
            for (auto k=i+1;k<j && !common.empty();++k) {
                const auto& next=get(reads[k].model);
                auto it=next.begin();
                std::size_t kept=0;
                for (auto x : common) {
                    while (it!=next.end() && it->transcript<x.transcript) ++it;
                    if (it==next.end()) break;
                    if (it->transcript!=x.transcript) continue;
                    x.evidence|=it->evidence;
                    common[kept++]=x;
                }
                common.resize(kept);
            }
        }
        const auto& model=j==i+1 ? first : common;
        if (model.empty()) continue;
        const auto gene=index.entries()[model.front().transcript].gene;
        bool ambiguous=false,exon=false,intron=false,mixed=false,all_span=true;
        for (auto x : model) {
            if (index.entries()[x.transcript].gene!=gene) { ambiguous=true; break; }
            const auto e=x.evidence;
            exon|=e==V::Exonic;
            intron|=e==V::Intronic;
            mixed|=!(e&V::Spanning) && ((e&V::Mixed) || ((e&V::Intronic) && (e&V::Exonic)));
            all_span&=bool(e&V::Spanning);
        }
        if (ambiguous) continue;
        const auto type=exon && !intron && !mixed ? 0 : all_span || (!exon && (intron || mixed)) ? 1 : 2;
        ++counts[gene][type];
    }
    column.entries.reserve(counts.size());
    for (const auto& [gene,count] : counts) column.entries.push_back({gene,count});
    std::sort(column.entries.begin(),column.entries.end(),[](auto& a,auto& b){return a.gene<b.gene;});
    return column;
}

} // namespace krinon::star2711b::solo
