#pragma once

#include "../common/barcode.hpp"
#include "../common/fastx.hpp"

#include <optional>

#include <chrono>
#include <cstddef>
#include <filesystem>
#include <memory>
#include <functional>
#include <span>
#include <vector>
#include "options.hpp"
#include "../sam/encode.hpp"
#include "../reference/view.hpp"
#include "../sam/config.hpp"
#include "../statistics/interface.hpp"

namespace krinon::star2711b {

// A movable value owns all bytes until the writer acknowledges completion.
struct RecordLocation {
    std::uint64_t coordinate, ordinal;
    std::uint32_t suborder, offset;
};
struct OutputBatch {
    BatchId batch;
    std::vector<EncodedFragment> fragments;
    std::string data;
    std::vector<RecordLocation> locations;
    BarcodeBatch barcodes;
    OriginalReads originals;
    std::string transcript_data;
    unsigned worker=0;
    std::uint32_t file_group=0;
};
// Called only when the final coordinate-ordered BAM records are emitted.
// The callback may append binary auxiliary fields, but never owns the buffer.
using SortedTags=std::function<void(std::uint64_t,std::string&)>;
class IOutputSink {
public:
    virtual ~IOutputSink() = default;
    virtual void setSortedTags(SortedTags) { throw std::logic_error("sorted BAM required"); }
    virtual Status begin(std::span<const std::byte> sam_header) = 0;
    // Encode into a worker-owned batch while projected fields are still live.
    virtual Status append(OutputBatch& batch, FragmentId id, ProjectedOutput& output) {
        auto encoded = encodeSam(id, output);
        if (auto* error = std::get_if<Failure>(&encoded)) return *error;
        batch.fragments.push_back(std::get<EncodedFragment>(std::move(encoded)));
        return std::monostate{};
    }
    // Unblock ordered producers when a different worker fails.
    virtual void stopWaiting() noexcept {}
    virtual Status submit(OutputBatch&&) = 0; // Blocking backpressure is permitted.
    // Complete batches write disjoint ranges; cross-fragment order is unspecified.
    virtual bool concurrentWrites() const noexcept { return false; }
    virtual Status finish(std::span<const std::byte> sj_table,
        const WorkerStatistics& run_statistics) = 0;
    virtual void cancel() noexcept = 0;
};

struct OutputFiles {
    std::filesystem::path sam;
    std::chrono::system_clock::time_point job_started, mapping_started;
    std::optional<std::string> outFileNamePrefix;
    bool write_junctions=true;
};
class IOutputSinkBackend {
public:
    virtual ~IOutputSinkBackend() = default;
    virtual Result<std::unique_ptr<IOutputSink>> open(const OutputFiles&) const = 0;
};
const IOutputSinkBackend& bufferedSamSinkBackend();
Status writeRunSummary(const OutputFiles&, std::span<const std::byte>, const WorkerStatistics&);
Result<std::unique_ptr<IOutputSink>> openAlignmentSink(
    OutputFiles, const OutputOptions&, const ReferenceMetadata&, unsigned threads);

} // namespace krinon::star2711b
