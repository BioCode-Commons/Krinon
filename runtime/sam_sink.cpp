#include "sam_sink.hpp"

#include <fstream>
#include <mutex>

namespace krinon::star2711b {
namespace {

class SamOptionSink final : public IOutputSink {
public:
    SamOptionSink(std::unique_ptr<IOutputSink> sink,const SamAttributes& a,
                  ReferenceView reference,const std::string& prefix,unsigned mates)
        : sink_(std::move(sink)),
          options_(a),mates_(mates) {
        if (a.custom) tags_.emplace(a,reference);
        if (a.fastx) for (unsigned m=0;m<mates;++m) {
            files_[m].exceptions(std::ios::badbit|std::ios::failbit);
            files_[m].open(prefix+"Unmapped.out.mate"+std::to_string(m+1));
        }
    }
    void setSortedTags(SortedTags tags) override { sink_->setSortedTags(std::move(tags)); }
    bool concurrentWrites() const noexcept override { return sink_->concurrentWrites(); }
    Status begin(std::span<const std::byte> header) override { return sink_->begin(header); }
    Status append(OutputBatch& batch,FragmentId id,ProjectedOutput& projected) override {
        if (options_.fastx && projected.disposition.count_as_unmapped_all) {
            const auto& orig=batch.originals.reads.at(id.ordinal-batch.originals.first);
            for (unsigned m=0;m<mates_;++m) {
                auto& out=batch.originals.output[m];
                const auto& raw=orig[m];
                const std::string_view header=orig[0].header;
                const auto sep=header.find_first_of(" \t");
                if (options_.number) { out+=header.front(); out+=std::to_string(id.ordinal+1); }
                else out+=header.substr(0,sep);
                out+=' ';
                out+=char('0'+m);
                const auto field=sep==header.npos ? sep : header.find_first_not_of(" \t",sep);
                const bool failed=field!=header.npos && header.substr(field+1,3)==":Y:";
                out+=failed ? ":Y: " : ":N: ";
                if (mates_==2) {
                    out+=' ';
                    for (bool mapped : projected.disposition.mate_mapped) out+=mapped ? '1' : '0';
                }
                out+='\n'; out+=raw.sequence;
                out+='\n';
                if (header.front()=='@') { out+="+\n"; out+=raw.quality; out+='\n'; }
            }
        }
        if (tags_) tags_->apply({batch.file_group,id.ordinal},projected.records);
        return sink_->append(batch,id,projected);
    }
    Status submit(OutputBatch&& batch) override {
        if (options_.fastx) {
            batch.originals.reads.clear();
            std::lock_guard lock(mutex_);
            for (unsigned m=0;m<mates_;++m) files_[m]<<batch.originals.output[m];
        }
        return sink_->submit(std::move(batch));
    }
    Status finish(std::span<const std::byte> junctions,const WorkerStatistics& stats) override {
        if (options_.fastx) for (unsigned m=0;m<mates_;++m) files_[m].close();
        return sink_->finish(junctions,stats);
    }
    void stopWaiting() noexcept override { sink_->stopWaiting(); }
    void cancel() noexcept override { sink_->cancel(); }
private:
    std::unique_ptr<IOutputSink> sink_;
    const SamAttributes& options_;
    unsigned mates_;
    std::optional<AttributeWriter> tags_;
    std::array<std::ofstream,2> files_;
    std::mutex mutex_;
};

} // namespace

void addSamOptions(std::unique_ptr<IOutputSink>& sink,const SamAttributes& a,
                   ReferenceView view,const std::string& prefix,unsigned mates) {
    if (a.custom || a.fastx)
        sink=std::make_unique<SamOptionSink>(std::move(sink),a,view,prefix,mates);
}

} // namespace krinon::star2711b
