#include "variant_mapping.hpp"
#include "../sam/variants.hpp"

#include <algorithm>
#include <stdexcept>

namespace krinon::star2711b {
namespace {

struct VariantWork final : StageWorkspace {
    std::unique_ptr<StageWorkspace> original,secondary;
    LegacyRandomState random{};
    RawFragment saved; // Reuse the input buffers between WASP checks on this worker.
    std::vector<VariantHit> hits;
    const WorkspaceIdentity& identity() const noexcept override { return original->identity(); }
    void reset() noexcept override {
        original->reset();
        if (secondary) secondary->reset();
        hits.clear();
    }
};

bool sameLocation(std::span<const SamRecord> before,std::span<const SamRecord> after) {
    // Compare the projector's normalized alignment blocks in fragment order. The comparison key
    // consists of the aligned geometry.
    while (true) {
        while (!before.empty() && (before.front().flag&4)) before=before.subspan(1);
        while (!after.empty() && (after.front().flag&4)) after=after.subspan(1);
        if (before.empty() || after.empty()) return before.empty() && after.empty();
        const auto& a=before.front();
        const auto& b=after.front();
        if (a.rname!=b.rname || a.position_1based!=b.position_1based || a.read_origin!=b.read_origin ||
            a.cigar.size()!=b.cigar.size()) return false;
        for (std::size_t i=0;i<a.cigar.size();++i)
            if (a.cigar[i].length!=b.cigar[i].length || a.cigar[i].operation!=b.cigar[i].operation) return false;
        before=before.subspan(1);
        after=after.subspan(1);
    }
}

unsigned wasp(const RawFragment& raw,std::span<const SamRecord> original,VariantWork& work,
              const WorkspaceFactory& factory,const FragmentComputer& map) {
    if (std::any_of(original.begin(),original.end(),[](const auto& r){return !(r.flag&4) && r.alignment_ordinal;}))
        return 2;
    const auto n=work.hits.size();
    if (n>10) return 7;
    if (std::any_of(work.hits.begin(),work.hits.end(),[](auto& h){return h.allele==4;})) return 3;
    if (!work.secondary) {
        auto result=factory();
        if (auto failure=std::get_if<Failure>(&result)) throw std::runtime_error(failure->message);
        work.secondary=std::get<std::unique_ptr<StageWorkspace>>(std::move(result));
    }
    unsigned observed=0;
    for (const auto& hit : work.hits) {
        if (hit.allele>2) { observed=1u<<n; break; }
        observed=2*observed+(hit.allele-1);
    }
    for (unsigned mask=0;mask<(1u<<n);++mask) {
        if (mask==observed) continue;
        auto alternate=raw;
        for (unsigned i=0;i<n;++i) {
            const auto& hit=work.hits[i];
            const auto allele=(mask>>(n-1-i))&1u;
            auto& mate=alternate.mates[static_cast<unsigned>(hit.mate)].value();
            mate.sequence.at(hit.offset)=hit.bases[allele];
        }
        auto mapped=map(std::move(alternate),*work.secondary,work.random);
        if (auto failure=std::get_if<Failure>(&mapped)) throw std::runtime_error(failure->message);
        const auto& records=std::get<FragmentEffects>(mapped).output.records;
        bool found=false;
        for (const auto& r : records) if (!(r.flag&4)) {
            if (r.alignment_ordinal) return 5;
            found=true;
        }
        if (!found) return 4;
        if (!sameLocation(original,records)) return 6;
    }
    return 1;
}

} // namespace

FragmentComputer withVariants(const SamAttributes& opt,const ReferenceMetadata& ref,WorkspaceFactory& factory,
                              FragmentComputer primary,WorkspaceFactory retry_factory,FragmentComputer retry) {
    if (opt.vcf.empty()) return primary;
    auto index=std::make_shared<VariantIndex>(opt.vcf,ref,opt.wasp);
    if (opt.wasp && !retry) {
        retry=primary;
        retry_factory=factory;
    }
    factory=[make=std::move(factory)]() -> Result<std::unique_ptr<StageWorkspace>> {
        auto result=make();
        if (auto error=std::get_if<Failure>(&result)) return *error;
        auto work=std::make_unique<VariantWork>();
        work->original=std::get<std::unique_ptr<StageWorkspace>>(std::move(result));
        return std::unique_ptr<StageWorkspace>(std::move(work));
    };
    const bool tags=std::any_of(opt.tags.begin(),opt.tags.end(),[](auto& t){return t=="vA" || t=="vG";});
    return [index=std::move(index),primary=std::move(primary),retry=std::move(retry),
            retry_factory=std::move(retry_factory),tags](RawFragment&& raw,StageWorkspace& workspace,
                                                      LegacyRandomState& rng) -> Result<FragmentEffects> {
        auto& work=static_cast<VariantWork&>(workspace);
        if (retry) work.saved=raw;
        auto result=primary(std::move(raw),*work.original,rng);
        auto* effects=std::get_if<FragmentEffects>(&result);
        // STAR projects alignment blocks from a merged read back to the pair. The single-end
        // variant arrays remain with the merged read.
        if (!effects || effects->deferred || effects->output.disposition.chimeric || effects->output.projected_pair) return result;
        auto records=std::span(effects->output.records);
        unsigned status=0;
        for (std::size_t i=0,j=0;i<records.size();i=j) {
            while (j<records.size() && records[j].alignment_ordinal==records[i].alignment_ordinal) ++j;
            auto group=records.subspan(i,j-i);
            work.hits.clear();
            for (auto& r : group) index->overlaps(r,work.hits);
            if (work.hits.empty()) continue;
            if (retry && records[i].alignment_ordinal==effects->output.best_ordinal)
                status=wasp(work.saved,records,work,retry_factory,retry);
            if (tags) VariantIndex::annotate(group,work.hits);
        }
        if (status) for (auto& r : records) if (!(r.flag&4))
            r.tags.push_back({{'v','W'},'i',std::to_string(status)});
        return result;
    };
}

} // namespace krinon::star2711b
