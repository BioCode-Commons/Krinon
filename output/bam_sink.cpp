#include "target.hpp"
#include "bam_sink.hpp"
#include "bam_codec.hpp"
#include "bgzf.hpp"
#include "bam_sort.hpp"

#include <fstream>
#include <mutex>
#include <stdexcept>

namespace krinon::star2711b {
namespace {

class BamSink final : public IOutputSink {
public:
    BamSink(OutputFiles files, OutputOptions options, const ReferenceMetadata& metadata, unsigned threads)
        : files_(std::move(files)), options_(std::move(options)), codec_(metadata) {
        if (options_.bam_unsorted) {
            plain_.open(prefix()+"Aligned.out.bam",options_.stdout_mode==OutputOptions::Unsorted);
        }
        if (options_.bam_sorted)
            sorted_ = std::make_unique<BamSort>(prefix()+"Aligned.sortedByCoord.out.bam",options_,metadata,threads);
    }
    void setSortedTags(SortedTags tags) override { tags_=std::move(tags); }
    bool concurrentWrites() const noexcept override { return true; }

    Status begin(std::span<const std::byte> header) override {
        const std::string_view text(reinterpret_cast<const char*>(header.data()), header.size());
        if (sorted_) sorted_->begin(codec_.header(text, true));
        if (options_.bam_unsorted) writeUnsorted(codec_.header(text, false));
        return std::monostate{};
    }
    Status append(OutputBatch& batch, FragmentId id, ProjectedOutput& output) override {
        const auto start=batch.data.size();
        std::uint32_t sub = 0;
        for (const auto& record : output.records) {
            const auto offset = batch.data.size();
            const auto key = codec_.append(batch.data, record, options_.no_quality);
            if (options_.bam_sorted) {
                if (offset > UINT32_MAX) throw std::length_error("BAM batch exceeds 4 GiB");
                batch.locations.push_back({key,id.ordinal,sub++,std::uint32_t(offset)});
            }
        }
        options_.checkRecord(batch.data.size()-start);
        return std::monostate{};
    }
    Status submit(OutputBatch&& batch) override {
        if (sorted_) sorted_->add(batch);
        if (options_.bam_unsorted && !batch.data.empty()) writeUnsorted(batch.data);
        return std::monostate{};
    }
    Status finish(std::span<const std::byte> junctions, const WorkerStatistics& stats) override {
        if (options_.bam_unsorted) {
            plain_ << BgzfEncoder::eof();
            plain_.close();
        }
        if (sorted_) sorted_->finish(tags_);
        return writeRunSummary(files_,junctions,stats);
    }
    void cancel() noexcept override {
        plain_.cancel();
    }

private:
    std::string prefix() const { return files_.outFileNamePrefix.value_or(files_.sam.string()+"."); }
    void writeUnsorted(std::string_view bytes) {
        // All CPU work, including compression and checksums, stays on the
        // producer. Serialize only complete compressed batches, never reads.
        BgzfEncoder encoder(options_.compression);
        std::string compressed;
        encoder.compress(bytes, compressed);
        std::lock_guard lock(mutex_);
        plain_.write(compressed.data(), compressed.size());
    }
    OutputFiles files_;
    OutputOptions options_;
    BamCodec codec_;
    SortedTags tags_;
    std::mutex mutex_;
    AlignmentTarget plain_;
    std::unique_ptr<BamSort> sorted_;
};

} // namespace

std::unique_ptr<IOutputSink> makeBamSink(OutputFiles files, OutputOptions options,
                                        const ReferenceMetadata& metadata, unsigned threads) {
    return std::make_unique<BamSink>(std::move(files), std::move(options), metadata, threads);
}
} // namespace krinon::star2711b
