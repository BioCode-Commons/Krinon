#pragma once

#include <utility>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <string>
#include <variant>
#include <vector>
#include "../common/stage.hpp"
#include "../reference/view.hpp"
#include "../reads/model.hpp"

namespace krinon::star2711b {

enum class HitOrder { Star2711b, BackendNative };
enum class SeedContract { Star2711bEquivalent, AlternativeStrategy };

// Delivery semantics are independent of algorithm tuning and native query capabilities.
struct SeedDeliveryContract {
    SeedContract strategy;
    HitOrder hit_order;
    bool exact_multiplicity;
    bool complete_occurrences; // Complete for each retained seed within the declared search domain.
    bool known_junction_projection;
    std::uint32_t hit_schema_version;
    std::string search_domain_id; // Identifies the versioned search semantics.
};

// Public snapshots own values; backend scratch may use packed arrays and arenas.
// [begin, end) in the combined forward read, before any strand reversal.
struct SplitSegment { ReadRange read; MateId mate; };
enum class CountPrecision { Exact, LowerBound };
struct MatchMultiplicity {
    std::uint64_t value;
    CountPrecision precision; // A capped value is a lower bound on repeat count.
};
struct OccurrenceHandle {
    OccurrenceSourceId source;
    OccurrenceSetId set;
};
struct OccurrenceSourceIdentity {
    OccurrenceSourceId source;
    FragmentId fragment;
    ReferenceGeneration generation;
    std::string reference_semantic_id;
    SeedDeliveryContract delivery;
};
struct Seed {
    ReadRange read; // Forward combined-read coordinates, independent of search direction.
    MateId mate;
    MatchMultiplicity multiplicity; // Count in the search domain before projection.
    OccurrenceHandle occurrences; // Opaque handle scoped to its source.
};
struct SeedHitBlock {
    ReadOffset read_start; // In the hit's oriented combined-read coordinate system.
    GenomeOffset genome_start;
    std::uint64_t length;
    MateId mate;
    std::optional<JunctionId> junction;
};
// One inclusive interval of accepted starts in oriented coordinates. The default selects zero
// blocks. Fallible sources still report errors for that selection.
struct SeedBlockInterval {
    std::uint64_t first = 1, last = 0;
    Orientation orientation = Orientation::Forward;
    bool includes(GenomeOffset start, Orientation strand) const noexcept {
        return strand == orientation && first <= start.value && start.value <= last;
    }
};
// A negative bit rules out a whole genomic region. Collisions, including
// between opposite strands, are harmless: the owner table is authoritative.
struct SeedBlockRegions {
    static constexpr unsigned shift = 23;
    std::array<std::uint64_t, 8> words{};

    void mark(std::uint64_t first_bin, std::uint64_t last_bin, unsigned bin_shift,
              Orientation orientation) noexcept {
        const auto first = first_bin >> (shift - bin_shift);
        const auto last = last_bin >> (shift - bin_shift);
        for (auto region = first; region <= last && region - first < 512; ++region) {
            const auto bit = (region & 511) ^ (std::uint64_t(orientation) << 8);
            words[bit >> 6] |= std::uint64_t{1} << (bit & 63);
        }
    }
    bool possible(std::uint64_t start, Orientation orientation) const noexcept {
        const auto bit = ((start >> shift) & 511) ^ (std::uint64_t(orientation) << 8);
        return (words[bit >> 6] >> (bit & 63)) & 1;
    }
};
// Borrow the immutable coordinate labels for the synchronous visit. Deliver the block
// conservatively whenever selection metadata is inconclusive.
struct SeedBlockSelection {
    std::array<std::span<const std::uint16_t>, 2> labels{};
    unsigned bin_shift = 0;
    std::uint16_t excluded_label = UINT16_MAX;
    const SeedBlockRegions* regions = nullptr;
    bool includes(GenomeOffset start, Orientation orientation) const noexcept {
        const auto strand = static_cast<unsigned>(orientation);
        if (strand >= labels.size() || bin_shift >= 64) return true;
        const auto bins = labels[strand];
        if (bins.empty()) return true;
        const auto bin = start.value >> bin_shift;
        if (bin >= bins.size()) return true;
        if (regions && !regions->possible(start.value, orientation)) return false;
        return bins[bin] != excluded_label;
    }
};
struct SeedHit {
    ChromosomeId chromosome;
    Orientation orientation;
    std::uint64_t visit_ordinal; // Zero-based ordinal in the projected stream.
    std::vector<SeedHitBlock> blocks; // One genomic block or ordered blocks across a known junction.
};
struct SeedHitView {
    ChromosomeId chromosome;
    Orientation orientation;
    std::uint64_t visit_ordinal;
    std::span<const SeedHitBlock> blocks; // Valid only during the callback.
};
struct SeedHitPage {
    std::vector<SeedHit> hits;
    bool end;
};
class ISeedHitCursor {
public:
    virtual ~ISeedHitCursor() = default;
    // Each cursor retains its own source/index leases and mutable iteration position.
    // Produce at most max_hits logical hits; empty pages are allowed only at EOF.
    virtual Status next(std::uint64_t max_hits, SeedHitPage& out) = 0; // Reuse caller-owned capacity.
};
class ISeedOccurrenceSource {
public:
    virtual ~ISeedOccurrenceSource() = default;
    virtual const OccurrenceSourceIdentity& identity() const noexcept = 0;
    // Fresh cursors support the anchor pass, distribution pass, and shadow replay.
    virtual Result<std::unique_ptr<ISeedHitCursor>> open(
        OccurrenceHandle) const = 0; // Caller supplies this source's handle; order is fixed by delivery.
    // The source owns its query and index buffers independently of worker scratch. The default
    // implementation adapts cursors. Hot backends can deliver stack-backed blocks using the same
    // public hit format.
    virtual Status visit(OccurrenceHandle handle,
        const std::function<bool(const SeedHitView&)>& callback) const {
        auto opened = open(handle);
        if (std::holds_alternative<Failure>(opened))
            return std::get<Failure>(std::move(opened));
        auto cursor = std::get<std::unique_ptr<ISeedHitCursor>>(std::move(opened));
        SeedHitPage page{};
        do {
            auto status = cursor->next(128, page);
            if (std::holds_alternative<Failure>(status)) return status;
            for (const auto& hit : page.hits)
                if (!callback(SeedHitView{hit.chromosome, hit.orientation,
                                          hit.visit_ordinal, hit.blocks}))
                    return std::monostate{};
        } while (!page.end);
        return std::monostate{};
    }
    // Direct projection for two unique ordinary hits on one strand. Success delivers one block per
    // handle in input order. On failure both streams remain available for normal visits.
    virtual bool uniquePairBlocks(OccurrenceHandle, OccurrenceHandle,
        std::array<SeedHitBlock, 2>&, Orientation&) const { return false; }
    // Visit oriented blocks in order. A block reference lasts for one callback. Stopping at the
    // donor ends delivery before the corresponding acceptor.
    virtual Status visitBlocks(OccurrenceHandle handle,
        const std::function<bool(const SeedHitBlock&, Orientation)>& callback) const {
        return visit(handle, [&callback](const SeedHitView& hit) {
            for (const auto& block : hit.blocks)
                if (!callback(block, hit.orientation)) return false;
            return true;
        });
    }
    // Apply selection to each block, including each side of a junction. Borrow labels and the
    // callback for this call. Propagate source errors even for filtered blocks. A false callback
    // stops delivery immediately.
    virtual Status visitSelectedBlocks(OccurrenceHandle handle, const SeedBlockSelection& selection,
        const std::function<bool(const SeedHitBlock&, Orientation)>& callback) const {
        return visitBlocks(handle, [&selection, &callback](const SeedHitBlock& block, Orientation orientation) {
            return !selection.includes(block.genome_start, orientation) || callback(block, orientation);
        });
    }
    virtual Status visitIntervalBlocks(OccurrenceHandle handle, const SeedBlockInterval& interval,
        const std::function<bool(const SeedHitBlock&, Orientation)>& callback) const {
        return visitBlocks(handle, [&interval, &callback](const SeedHitBlock& block, Orientation strand) {
            return !interval.includes(block.genome_start, strand) || callback(block, strand);
        });
    }
    // Anchoring uses oriented genomic starts alone. Visit the donor before the acceptor and stop
    // the entire stream on false. Backends can defer read coordinates and block metadata until
    // distribution.
    virtual Status visitAnchors(OccurrenceHandle handle,
        const std::function<bool(GenomeOffset, Orientation)>& callback) const {
        return visit(handle, [&callback](const SeedHitView& hit) {
            for (const auto& block : hit.blocks)
                if (!callback(block.genome_start, hit.orientation)) return false;
            return true;
        });
    }

    // Synchronous borrowed batches amortize type erasure over several hits.
    // A false callback discards the remaining stream. An override that prepares
    // hits ahead of consumption must preserve its per-hit visitor's early-stop
    // and error ordering; the default adapter inherits visit()'s behavior.
    virtual Status visitBatch(OccurrenceHandle handle,
        const std::function<bool(std::span<const SeedHitView>)>& callback) const {
        return visit(handle,[&callback](const SeedHitView& hit) {
            return callback(std::span(&hit,1));
        });
    }

};
struct BackendTrace {
    std::string schema_id;
    std::uint32_t schema_version;
    std::vector<std::byte> payload; // Optional diagnostic data stored by value.
};
// Mapping owns its source exclusively. Sharing is paid for only when a
// caller retains a batch/source; promotion keeps the published object stable.
class SeedOccurrenceLease {
public:
    SeedOccurrenceLease() = default;
    SeedOccurrenceLease(const SeedOccurrenceLease& other) : shared_(other.share()), view_(shared_.get()) {}
    SeedOccurrenceLease& operator=(const SeedOccurrenceLease& other) {
        if (this != &other) { auto retained = other.share(); reset(); shared_ = std::move(retained); view_ = shared_.get(); }
        return *this;
    }
    SeedOccurrenceLease(SeedOccurrenceLease&& other) noexcept { *this = std::move(other); }
    SeedOccurrenceLease& operator=(SeedOccurrenceLease&& other) noexcept {
        if (this != &other) {
            reset(); owned_ = std::move(other.owned_); shared_ = std::move(other.shared_);
            view_ = std::exchange(other.view_, nullptr); owner_ = std::exchange(other.owner_, nullptr);
        }
        return *this;
    }
    template<class T> SeedOccurrenceLease& operator=(std::shared_ptr<T> source) {
        reset(); shared_ = std::move(source); view_ = shared_.get(); return *this;
    }
    const ISeedOccurrenceSource* get() const noexcept { return view_; }
    const ISeedOccurrenceSource* operator->() const noexcept { return view_; }
    explicit operator bool() const noexcept { return view_ != nullptr; }
    operator std::shared_ptr<const ISeedOccurrenceSource>() const { return share(); }
    operator std::weak_ptr<const ISeedOccurrenceSource>() const { return share(); }
    void reset() noexcept { owned_.reset(); shared_.reset(); view_ = nullptr; owner_ = nullptr; }
    void publish(std::unique_ptr<ISeedOccurrenceSource> source, const void* owner) {
        reset(); owned_ = std::move(source); view_ = owned_.get(); owner_ = owner;
    }
    // The producing workspace can reclaim exclusively held scratch. A shared publication remains
    // immutable for the lifetime of its owners.
    std::unique_ptr<ISeedOccurrenceSource> reclaim(const void* owner) {
        auto result = owner == owner_ ? std::move(owned_) : nullptr;
        reset(); return result;
    }
private:
    std::shared_ptr<const ISeedOccurrenceSource> share() const {
        std::lock_guard lock(promotion_);
        if (owned_) shared_ = std::move(owned_);
        return shared_;
    }
    mutable std::mutex promotion_;
    mutable std::unique_ptr<ISeedOccurrenceSource> owned_;
    mutable std::shared_ptr<const ISeedOccurrenceSource> shared_;
    const ISeedOccurrenceSource* view_ = nullptr;
    const void* owner_ = nullptr;
};

struct SeedBatch {
    ReferenceGeneration generation;
    std::vector<SplitSegment> splits;
    SeedDeliveryContract delivery;
    std::vector<Seed> seeds; // Logical seeds in delivery order.
    SeedOccurrenceLease occurrences;
    std::optional<BackendTrace> native_trace; // STAR PC/summary data stays in a versioned trace.
    StageMarkers markers;
};

} // namespace krinon::star2711b
