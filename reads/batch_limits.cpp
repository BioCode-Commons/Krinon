#include "raw.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace krinon::star2711b {
namespace {

// Reframe complete fragments, without breaking pairs or changing read IDs.
// The underlying prefetch window is independent of per-worker payload limits.
class LimitedSource final : public IReadSource {
    std::unique_ptr<IReadSource> source_;
    BatchLimits limits_;
    ReadBatch pending_{};
    std::size_t offset_=0;
    std::uint64_t batch_=0;
    std::uint64_t target(std::uint64_t n) const {
        return std::min(n,limits_.input_bytes);
    }

    std::uint64_t bytes(std::size_t i) const {
        const auto& f=pending_.fragments[i];
        std::uint64_t n=0;
        for (const auto& m:f.mates) if (m)
            n+=m->header.size()+m->sequence.size()+m->header_extra.size()+
               (m->quality ? m->quality->size() : 0);
        if (!pending_.barcodes.reads.empty()) {
            const auto& r=pending_.barcodes.reads[i];
            n+=r.sequence.size()+r.quality.size();
        }
        if (!pending_.originals.tags.empty())
            for (const auto& tags:pending_.originals.tags[i]) n+=tags.size();
        return n;
    }
public:
    LimitedSource(std::unique_ptr<IReadSource> source,BatchLimits limits)
        :source_(std::move(source)),limits_(limits) {}
    Status prepareParallel(std::uint64_t n,std::uint32_t threads,std::uint64_t count) override {
        return source_->prepareParallel(target(n),threads,count);
    }
    void cancel() noexcept override { source_->cancel(); }
    Result<std::optional<ReadBatch>> next(std::uint64_t n) override {
        if (offset_==pending_.fragments.size()) {
            auto input=source_->next(target(n));
            if (auto* error=std::get_if<Failure>(&input)) return *error;
            auto& batch=std::get<std::optional<ReadBatch>>(input);
            if (!batch) return std::optional<ReadBatch>{};
            pending_=std::move(*batch);
            offset_=0;
        }
        auto end=offset_;
        std::uint64_t space=limits_.input_bytes;
        while (end<pending_.fragments.size() && end-offset_<limits_.max_fragments) {
            const auto& mates=pending_.fragments[end].mates;
            if (limits_.equal_mates && mates[0] && mates[1] &&
                (mates[0]->header.size()!=mates[1]->header.size() ||
                 mates[0]->sequence.size()!=mates[1]->sequence.size()))
                return Failure{ErrorKind::Input,Stage::Input,{},1,"mate lengths differ with --readMatesLengthsIn Equal"};
            if (limits_.suffix_limit!=UINT32_MAX) {
                const auto a=mates[0] ? mates[0]->sequence.size() : 0;
                const auto b=mates[1] ? mates[1]->sequence.size() : 0;
                const auto overlap=limits_.min_overlap;
                const auto bound=overlap && overlap<=std::min(a,b) ? a+b-overlap : std::max(a,b);
                if (bound>limits_.suffix_limit)
                    return Failure{ErrorKind::Input,Stage::Input,{},1,"read length exceeds --genomeSuffixLengthMax"};
            }
            const auto size=bytes(end);
            if (size>space) break;
            space-=size;
            ++end;
        }
        if (end==offset_) return Failure{ErrorKind::Input,Stage::Input,{},1,
            "one input fragment exceeds --limitIObufferSize"};
        const BatchId id{batch_++};
        if (!offset_ && end==pending_.fragments.size()) {
            auto whole=std::exchange(pending_,ReadBatch{});
            whole.id=id;
            return std::optional<ReadBatch>{std::move(whole)};
        }
        ReadBatch part{id,{}};
        part.barcodes.first=part.originals.first=pending_.fragments[offset_].id.ordinal;
        // Quality counters belong to the whole source batch. Transfer once.
        part.barcodes.rna_bases=std::exchange(pending_.barcodes.rna_bases,0);
        part.barcodes.rna_q30=std::exchange(pending_.barcodes.rna_q30,0);
        const auto moveRows=[&](auto& to,auto& from) {
            if (from.empty()) return;
            to.reserve(end-offset_);
            for (auto i=offset_;i<end;++i) to.push_back(std::move(from[i]));
        };
        moveRows(part.fragments,pending_.fragments);
        moveRows(part.barcodes.reads,pending_.barcodes.reads);
        moveRows(part.barcodes.smart,pending_.barcodes.smart);
        moveRows(part.originals.reads,pending_.originals.reads);
        moveRows(part.originals.tags,pending_.originals.tags);
        offset_=end;
        return std::optional<ReadBatch>{std::move(part)};
    }
};
} // namespace

std::unique_ptr<IReadSource> limitBatches(std::unique_ptr<IReadSource> source,BatchLimits limits) {
    return std::make_unique<LimitedSource>(std::move(source),limits);
}

} // namespace krinon::star2711b
