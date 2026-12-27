#pragma once

#include "../common/barcode.hpp"
#include "../common/fastx.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include "input_config.hpp"

namespace krinon::star2711b {

enum class FastxFormat : std::uint8_t { Fasta, Fastq };
struct RawMate {
    std::string header, sequence;
    std::optional<std::string> quality; // Output quality, "*" for FASTA.
    std::string header_extra;
};
struct RawFragment {
    FragmentId id;
    Layout layout;
    FastxFormat format; // Detected per fragment from mate 1, matching STAR's readFileType.
    std::array<std::optional<RawMate>, 2> mates; // Presence is explicit; empty sequence is valid.
    char legacy_read_filter;
};
struct ReadBatch {
    BatchId id;
    std::vector<RawFragment> fragments; // Owns complete paired records in input order.
    BarcodeBatch barcodes;
    OriginalReads originals;
};
class IReadSource {
public:
    virtual ~IReadSource() = default;
    // Prepare before starting workers; capable sources make next() concurrent.
    virtual Status prepareParallel(std::uint64_t, std::uint32_t,
                                   std::uint64_t = UINT64_MAX) { return std::monostate{}; }
    virtual bool concurrentReads() const noexcept { return false; }
    // A null batch signals clean EOF. Uneven mate counts produce a Failure.
    virtual Result<std::optional<ReadBatch>> next(std::uint64_t target_bytes) = 0;
    virtual void cancel() noexcept = 0;
};
// Backends own byte transport and FASTQ framing. Read preparation and mapping share the same
// interface across I/O strategies.
std::unique_ptr<IReadSource> limitBatches(std::unique_ptr<IReadSource>,BatchLimits);
class IReadSourceBackend {
public:
    virtual ~IReadSourceBackend() = default;
    virtual Result<std::unique_ptr<IReadSource>> open(const InputSpec&) const = 0;
};
const IReadSourceBackend& fastqSourceBackend();
// Compatibility names for the same parallel pread implementation.
const IReadSourceBackend& memoryMappedFastqBackend();
const IReadSourceBackend& bufferedFastqBackend();
Result<std::unique_ptr<IReadSource>> openReadSource(const InputSpec&);

// RawFragment is a transport envelope only; typed batches enter alignment preparation.
struct RawSingleRead {
    FragmentId id;
    FastxFormat format;
    RawMate mate;
    char legacy_read_filter;
};
struct RawReadPair {
    FragmentId id;
    FastxFormat format;
    std::array<RawMate, 2> mates;
    char legacy_read_filter;
};
struct SingleReadBatch { BatchId id; std::vector<RawSingleRead> reads; };
struct PairedReadBatch { BatchId id; std::vector<RawReadPair> pairs; };
Result<SingleReadBatch> takeSingleBatch(ReadBatch&&); // Require a single-end envelope.
Result<PairedReadBatch> takePairedBatch(ReadBatch&&); // Require a complete pair.

} // namespace krinon::star2711b
