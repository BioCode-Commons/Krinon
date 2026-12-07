#include "krinon_native_window.hpp"
#include "../seed_search/sa_delivery_native.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace krinon::star2711b {
namespace {

constexpr std::uint16_t vacant = std::numeric_limits<std::uint16_t>::max();

class NativeWindowWorkspace final : public StageWorkspace {
public:
    NativeWindowWorkspace(const ReferenceView& reference, WindowConfig config, bool bitmap)
        : config(config), identity_{"krinon-native-window-v1", 2, std::string(reference.semantic_id)} {
        for (auto& bins : owners) bins.assign(config.winBinN, vacant);
        if (bitmap) for (unsigned strand = 0; strand < 2; ++strand) {
            const auto words = config.winBinN / 64 + (config.winBinN % 64 != 0);
            presence[strand].assign(words, 0);
            touched_words[strand].reserve(words);
        }
        spare_seeds.resize(config.alignWindowsPerReadNmax);
        for (auto& touched : changed) touched.reserve(256);
        chromosome.resize(config.winBinN);
        const auto& entries = reference.metadata->chromosomes;
        std::size_t current = 0;
        for (std::uint64_t bin = 0; bin < config.winBinN; ++bin) {
            const auto coordinate = (bin >> config.winBinChrNbits) <<
                (config.winBinChrNbits + config.winBinNbits);
            while (current + 1 < entries.size() && coordinate >= entries[current + 1].start.value) ++current;
            chromosome[bin] = entries[current].id;
        }
    }
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override {
        for (unsigned strand = 0; strand < 2; ++strand) {
            for (const auto bin : changed[strand]) owners[strand][bin] = vacant;
            changed[strand].clear();
            for (const auto word : touched_words[strand]) presence[strand][word] = 0;
            touched_words[strand].clear();
        }
    }
    void buildPresence() {
        for (unsigned strand = 0; strand < 2; ++strand) {
            for (const auto bin : changed[strand]) {
                auto& word = presence[strand][bin / 64];
                if (word == 0) touched_words[strand].push_back(bin / 64);
                word |= std::uint64_t{1} << (bin % 64);
            }
        }
    }
    void paint(unsigned strand, std::uint64_t first, std::uint64_t end, std::uint16_t id) {
        auto& bins = owners[strand];
        auto& touched = changed[strand];
        for (auto bin = first; bin < end; ++bin) {
            if (bins[bin] == vacant) touched.push_back(bin);
            bins[bin] = id;
        }
    }
    bool anchor(std::uint64_t position, Orientation orientation,
                std::vector<AlignmentWindow>& windows, std::size_t& used) {
        const auto bin = position >> config.winBinNbits;
        const auto strand = static_cast<unsigned>(orientation);
        auto& bins = owners[strand];
        if (bins[bin] != vacant) return true;
        const auto chr = chromosome[bin];
        auto first = bin, last = bin;
        std::uint16_t left = vacant, right = vacant;
        const auto minimum = bin > config.winAnchorDistNbins ? bin - config.winAnchorDistNbins : 0;
        for (auto probe = bin; probe > minimum;) {
            --probe;
            if (bins[probe] == vacant) continue;
            if (chromosome[probe].value == chr.value) {
                left = bins[probe];
                first = windows[left].first_bin.value;
                paint(strand, probe + 1, bin + 1, left);
            }
            break;
        }
        const auto maximum = std::min(config.winBinN, bin + config.winAnchorDistNbins + 1);
        for (auto probe = bin + 1; probe < maximum; ++probe) {
            if (bins[probe] == vacant) continue;
            if (chromosome[probe].value == chr.value) {
                right = bins[probe];
                last = windows[right].last_bin_inclusive.value;
                paint(strand, bin, last + 1, left == vacant ? right : left);
            }
            break;
        }
        if (left != vacant || right != vacant) {
            auto& kept = windows[left == vacant ? right : left];
            kept.first_bin = BinId{first};
            kept.last_bin_inclusive = BinId{last};
            if (left != vacant && right != vacant) windows[right].alive = false;
            return true;
        }
        // The last configured slot is an algorithmic stop, not an emitted window.
        if (used + 1 >= config.alignWindowsPerReadNmax) return false;
        if (used == windows.size()) {
            windows.emplace_back();
            windows.back().seeds.swap(spare_seeds[used]);
        }
        auto& window = windows[used];
        window.seeds.clear();
        window.id = WindowId{used};
        window.chromosome = chr;
        window.orientation = orientation;
        window.first_bin = window.last_bin_inclusive = BinId{bin};
        window.alive = true;
        window.minimum_recordable_length = 0;
        window.last_anchor.reset();
        paint(strand, bin, bin + 1, used++);
        return true;
    }
    void flank(AlignmentWindow& window) {
        const auto strand = static_cast<unsigned>(window.orientation);
        auto first = window.first_bin.value, last = window.last_bin_inclusive.value;
        unsigned distance = 0;
        while (first && distance < config.winFlankNbins &&
               chromosome[first - 1].value == window.chromosome.value) { --first; ++distance; }
        paint(strand, first, window.first_bin.value, window.id.value);
        distance = 0;
        while (last + 1 < config.winBinN && distance < config.winFlankNbins &&
               chromosome[last + 1].value == window.chromosome.value) { ++last; ++distance; }
        paint(strand, window.last_bin_inclusive.value + 1, last + 1, window.id.value);
        window.first_bin = BinId{first};
        window.last_bin_inclusive = BinId{last};
    }
    bool distribute(const SeedHitBlock& block, Orientation orientation, const Seed& seed,
                    std::uint64_t read_length, std::vector<AlignmentWindow>& windows) {
        const auto id = owners[static_cast<unsigned>(orientation)][block.genome_start.value >> config.winBinNbits];
        if (id == vacant) return true;
        auto& window = windows[id];
        const bool anchor = seed.multiplicity.value <= config.winAnchorMultimapNmax;
        if (!anchor && block.length < window.minimum_recordable_length) return true;
        auto& entries = window.seeds;
        const auto start = block.read_start.value;
        const auto junction = block.junction.value_or(JunctionId{WindowJunction::absent}).value;
        const WindowSeed entry{block.read_start, block.genome_start, block.length,
            seed.multiplicity.value, anchor, block.mate, block.junction};
        for (std::size_t i = 0; i < entries.size(); ++i) {
            const auto& previous = entries[i];
            const auto previous_start = previous.read_start.value;
            const auto previous_end = previous_start + previous.length;
            if (previous.mate != block.mate || previous.sjdb.encoded() != junction ||
                block.genome_start.value + previous_start != previous.genome_start.value + start) continue;
            if (!((start >= previous_start && start < previous_end) ||
                  (start + block.length >= previous_start && start + block.length < previous_end))) continue;
            if (block.length <= previous.length) return true;
            std::size_t slot = 0;
            while (slot < entries.size() && (slot == i || entries[slot].read_start.value <= start)) ++slot;
            if (slot > i) --slot;
            if (slot < i) std::move_backward(entries.begin() + slot, entries.begin() + i, entries.begin() + i + 1);
            else std::move(entries.begin() + i + 1, entries.begin() + slot + 1, entries.begin() + i);
            entries[slot] = entry;
            return true;
        }
        if (entries.size() == config.seedPerWindowNmax) {
            auto shortest = read_length + 1;
            for (const auto& old : entries) if (!old.anchor) shortest = std::min(shortest, old.length);
            window.minimum_recordable_length = shortest;
            if (shortest == read_length + 1) return false;
            if (!anchor && block.length < shortest) return true;
            std::erase_if(entries, [shortest](const WindowSeed& old) { return !old.anchor && old.length <= shortest; });
        }
        if (anchor || block.length > window.minimum_recordable_length) {
            auto slot = entries.end();
            while (slot != entries.begin() && slot[-1].read_start.value > start) --slot;
            entries.insert(slot, entry);
        }
        return true;
    }
    // These buffers retain capacity across reads; ranges index only this read.
    struct CachedBlock {
        SeedHitBlock block;
        Orientation orientation;
        CachedBlock(const SeedHitBlock& value, Orientation strand) : block(value), orientation(strand) {}
    };
    static_assert(sizeof(CachedBlock) == 56);
    // A stopped anchor stream is only a prefix and must not replace distribution.
    struct CachedRange { std::size_t first, end; bool complete; };
    std::vector<CachedBlock> cached_blocks;
    std::vector<CachedRange> cached_ranges;
    void shrink(std::vector<AlignmentWindow>& windows, std::size_t used) {
        for (auto i = used; i < windows.size(); ++i) {
            // Keep the larger allocation if callers alternate output batches.
            if (i < spare_seeds.size() && spare_seeds[i].capacity() < windows[i].seeds.capacity())
                spare_seeds[i].swap(windows[i].seeds);
        }
        windows.resize(used);
    }
    std::vector<std::vector<WindowSeed>> spare_seeds;
    WindowConfig config;
    std::array<std::vector<std::uint16_t>, 2> owners;
    std::array<std::vector<std::uint64_t>, 2> changed;
    std::vector<ChromosomeId> chromosome;
    std::array<std::vector<std::uint64_t>, 2> presence, touched_words;
private:
    WorkspaceIdentity identity_;
};

// Stable consumer types share the anchor walker between native and bitmap.
// Only the cache and original window algorithms mutate; pass inputs are values.
struct AnchorConsumer {
    NativeWindowWorkspace& scratch;
    std::vector<AlignmentWindow>& windows;
    std::size_t& used;
    bool& complete;
    [[gnu::always_inline]] bool operator()(const SeedHitBlock& block, Orientation strand) const {
        scratch.cached_blocks.emplace_back(block, strand);
        complete = scratch.anchor(block.genome_start.value, strand, windows, used);
        return complete;
    }
};
struct DistributionConsumer {
    NativeWindowWorkspace& scratch;
    const Seed seed;
    const std::uint64_t read_length;
    WindowBatch& out;
    [[gnu::always_inline]] bool operator()(const SeedHitBlock& block, Orientation strand) const {
        const auto keep = scratch.distribute(block, strand, seed, read_length, out.windows);
        if (!keep) { out.markers.legacy_map_marker = 999905; out.markers.normal_early_stop = true; }
        return keep;
    }
};

class KrinonNativeWindowBuilder final : public IWindowBuilder {
public:
    explicit KrinonNativeWindowBuilder(ReferenceLease reference, bool bitmap)
        : reference_(std::move(reference)), bitmap_(bitmap) {}
    std::string_view backendId() const noexcept override { return "krinon-native-window-v1"; }
    Status validateSeedContract(const SeedDeliveryContract& contract, const WindowConfig&) const override {
        if (contract.strategy == SeedContract::Star2711bEquivalent &&
            contract.exact_multiplicity && contract.complete_occurrences && contract.known_junction_projection &&
            contract.hit_schema_version == 1) return std::monostate{};
        return Failure{ErrorKind::Config, Stage::Window, {}, 1, "window requires complete occurrences"};
    }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WindowConfig& config,
        const ReferenceView& reference, const CompatibilityLimits&, const WorkspaceBudget&) const override {
        return std::unique_ptr<StageWorkspace>(std::make_unique<NativeWindowWorkspace>(reference, config, bitmap_));
    }
    Status build(const MappingRead& read, const SeedBatch& seeds, const ReferenceView& reference,
        const WindowConfig&, StageWorkspace& workspace, WindowBatch& out) const override {
        // The view is borrowed once and dies before this synchronous call returns.
        // The batch's source lease remains alive throughout all anchor/replay work.
        SuffixSeedNativeView native;
        auto& scratch = static_cast<NativeWindowWorkspace&>(workspace);
        if (seeds.occurrences && seeds.occurrences->borrowNativeView(native)) {
            if (bitmap_) return buildImpl<true, true>(read, seeds, reference, scratch, out, native);
            return buildImpl<true, false>(read, seeds, reference, scratch, out, native);
        }
        return buildImpl<false, false>(read, seeds, reference, scratch, out, native);
    }
private:
    template<bool Native, bool Bitmap>
    Status buildImpl(const MappingRead& read, const SeedBatch& seeds, const ReferenceView& reference,
        NativeWindowWorkspace& scratch, WindowBatch& out, const SuffixSeedNativeView& native) const {
        scratch.reset();
        out.generation = reference.generation;
        out.markers = seeds.markers;
        if (seeds.markers.normal_early_stop) { scratch.shrink(out.windows, 0); return std::monostate{}; }
        std::size_t used = 0;
        scratch.cached_blocks.clear();
        scratch.cached_ranges.clear();
        for (const auto& seed : seeds.seeds) {
            if (seed.multiplicity.value > scratch.config.winAnchorMultimapNmax) continue;
            const auto first = scratch.cached_blocks.size();
            bool complete = true;
            const AnchorConsumer anchor{scratch, out.windows, used, complete};
            const auto status = [&] {
                if constexpr (Native) return native.visitBlocks(seed.occurrences, anchor);
                else return seeds.occurrences->visitBlocks(seed.occurrences, anchor);
            }();
            if (std::holds_alternative<Failure>(status)) return status;
            scratch.cached_ranges.push_back({first, scratch.cached_blocks.size(), complete});
        }
        scratch.shrink(out.windows, used);
        for (auto& window : out.windows) if (window.alive) scratch.flank(window);
        if constexpr (Bitmap) scratch.buildPresence();
        // Distribution never repaints/resizes owner bins. Borrow them only
        // after anchoring/flanking, for these synchronous uncached visits.
        const SeedBlockSelection selection{{std::span<const std::uint16_t>(scratch.owners[0]),
            std::span<const std::uint16_t>(scratch.owners[1])}, scratch.config.winBinNbits, vacant};
        const PreparedNativeSeedBlockSelection prepared({selection,
            {std::span<const std::uint64_t>(scratch.presence[0]),
             std::span<const std::uint64_t>(scratch.presence[1])}});
        std::size_t range_index = 0;
        for (const auto& seed : seeds.seeds) {
            const DistributionConsumer distribute{scratch, seed, read.budget.legacy_Lread, out};
            const NativeWindowWorkspace::CachedRange* cached = nullptr;
            if (seed.multiplicity.value <= scratch.config.winAnchorMultimapNmax)
                cached = &scratch.cached_ranges[range_index++];
            if (cached && cached->complete) {
                for (auto i = cached->first; i < cached->end; ++i) {
                    const auto& hit = scratch.cached_blocks[i];
                    if (!distribute(hit.block, hit.orientation)) break;
                }
            } else {
                // An anchor-capacity stop cached only a prefix. Replay the full
                // original block stream so the distribution pass is unchanged.
                const auto status = [&] {
                    if constexpr (Native && Bitmap) {
                        return native.visitSelectedBlocks(seed.occurrences, prepared, distribute);
                    } else if constexpr (Native) {
                        return native.visitSelectedBlocks(seed.occurrences, selection, distribute);
                    } else return seeds.occurrences->visitSelectedBlocks(seed.occurrences, selection, distribute);
                }();
                if (std::holds_alternative<Failure>(status)) return status;
            }
            if (out.markers.normal_early_stop) { scratch.shrink(out.windows, 0); break; }
        }
        return std::monostate{};
    }
private:
    ReferenceLease reference_;
    bool bitmap_;
};

} // namespace

Result<std::shared_ptr<const IWindowBuilder>> makeKrinonNativeWindowBuilder(ReferenceLease reference, bool bitmap) {
    return std::shared_ptr<const IWindowBuilder>(std::make_shared<KrinonNativeWindowBuilder>(std::move(reference), bitmap));
}

} // namespace krinon::star2711b
