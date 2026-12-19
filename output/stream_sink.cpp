#include "target.hpp"
#include "sink.hpp"
#include "bam_sink.hpp"

#include <condition_variable>
#include <fstream>
#include <map>
#include <mutex>
#include <stdexcept>

namespace krinon::star2711b {
namespace {

Failure error(std::string message) {
    return {ErrorKind::Io, Stage::Commit, {}, 1, std::move(message)};
}

class StreamSink final : public IOutputSink {
public:
    StreamSink(OutputFiles files, OutputOptions options, unsigned threads)
        : files_(std::move(files)), options_(std::move(options)), window_(2 * threads + 1) {}

    bool concurrentWrites() const noexcept override { return true; }

    Status begin(std::span<const std::byte> header) override {
        if (!options_.sam) return std::monostate{};
        sam_.open(files_.sam, options_.stdout_mode==OutputOptions::Sam);
        if (!sam_.write(reinterpret_cast<const char*>(header.data()), header.size()))
            return error("failed to write SAM header to " + files_.sam.string());
        return std::monostate{};
    }

    Status append(OutputBatch& batch, FragmentId, ProjectedOutput& projected) override {
        if (!options_.sam) return std::monostate{};
        if (options_.no_quality)
            for (auto& r : projected.records) r.quality = "*";
        const auto offset=batch.data.size();
        appendSamRecords(batch.data, projected);
        options_.checkRecord(batch.data.size()-offset);
        return std::monostate{};
    }

    Status submit(OutputBatch&& batch) override {
        if (!options_.sam) return std::monostate{};
        std::unique_lock lock(mutex_);
        if (!options_.keep_input_order) return write(batch.data);
        const auto id = batch.batch.value;
        ready_.wait(lock, [&] { return stopped_ || id < next_ + window_; });
        if (stopped_) return error("ordered output interrupted");
        if (id < next_) return error("duplicate input batch");
        if (id != next_) {
            if (!pending_.try_emplace(id, std::move(batch.data)).second)
                return error("duplicate pending input batch");
            return std::monostate{};
        }
        if (auto s = write(batch.data); std::holds_alternative<Failure>(s)) return s;
        ++next_;
        while (!pending_.empty() && pending_.begin()->first == next_) {
            if (auto s = write(pending_.begin()->second); std::holds_alternative<Failure>(s)) return s;
            pending_.erase(pending_.begin());
            ++next_;
        }
        lock.unlock();
        ready_.notify_all();
        return std::monostate{};
    }

    Status finish(std::span<const std::byte> junctions, const WorkerStatistics& stats) override {
        if (!pending_.empty()) return error("missing input batch in ordered SAM output");
        if (options_.sam) {
            sam_.close();
            if (!sam_) return error("failed to close SAM output");
        }
        return writeRunSummary(files_, junctions, stats);
    }

    void stopWaiting() noexcept override {
        { std::lock_guard lock(mutex_); stopped_ = true; }
        ready_.notify_all();
    }
    void cancel() noexcept override { stopWaiting(); sam_.cancel(); }

private:
    Status write(const std::string& data) {
        if (!sam_.write(data.data(), data.size())) return error("failed to write SAM records");
        return std::monostate{};
    }
    OutputFiles files_;
    OutputOptions options_;
    AlignmentTarget sam_;
    std::mutex mutex_;
    std::condition_variable ready_;
    std::uint64_t next_{}, window_;
    bool stopped_{};
    std::map<std::uint64_t, std::string> pending_;
};
} // namespace

Result<std::unique_ptr<IOutputSink>> openAlignmentSink(
    OutputFiles files, const OutputOptions& options, const ReferenceMetadata& reference, unsigned threads) {
    if (options.bam_unsorted || options.bam_sorted) {
        try { return makeBamSink(std::move(files), options, reference, threads); }
        catch (const std::exception& e) { return error(std::string("cannot open BAM output: ") + e.what()); }
    }
    if (options.sam && !options.max_record && !options.keep_input_order && !options.no_quality && options.stdout_mode!=OutputOptions::Sam)
        return bufferedSamSinkBackend().open(files);
    return std::unique_ptr<IOutputSink>(std::make_unique<StreamSink>(std::move(files), options, threads));
}
} // namespace krinon::star2711b
