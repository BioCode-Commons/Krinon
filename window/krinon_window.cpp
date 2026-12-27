#include "krinon_window.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <optional>

namespace krinon::star2711b {
namespace {

constexpr std::uint16_t vacant = std::numeric_limits<std::uint16_t>::max();

class WindowWorkspace final : public StageWorkspace {
public:
    WindowWorkspace(const ReferenceView& reference, WindowConfig config)
        : config(config), identity_{"krinon-window-v1", 2, std::string(reference.semantic_id)} {
        for (auto& bins : owners) bins.assign(config.winBinN, vacant);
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
#ifndef KRINON_LATE_WINDOW_FLANKS
        if (config.winAnchorDistNbins == 9 && config.winFlankNbins == 4 && config.winBinN <= vacant) {
            sides.resize(config.winBinN);
            for (std::size_t i = 0; i < chromosome.size(); ++i) {
                auto lo = i, hi = i;
                while (lo && i - lo < 5 && chromosome[lo - 1].value == chromosome[i].value) --lo;
                while (hi + 1 < chromosome.size() && hi - i < 5 &&
                       chromosome[hi + 1].value == chromosome[i].value) ++hi;
                sides[i] = {std::uint16_t(lo), std::uint16_t(hi),
                            std::uint16_t(lo + (i - lo == 5)), std::uint16_t(hi - (hi - i == 5))};
            }
        }
#endif
    }
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override {
        for (unsigned strand = 0; strand < 2; ++strand) {
            for (const auto bin : changed[strand]) owners[strand][bin] = vacant;
            changed[strand].clear();
            auto* data = owners[strand].data();
            for (const auto [first, end] : marked[strand])
                std::fill(data + first, data + end, vacant);
            marked[strand].clear();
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

    struct Side {
        std::uint16_t probe_left, probe_right, first, last;
    };
    struct Range { std::uint16_t first, end; };
    std::vector<Side> sides;
    std::array<std::vector<Range>, 2> marked;

    // With distance 9, two distinct windows have at least 10 bins between
    // their outermost anchors. Their 4-bin flanks are therefore disjoint.
    // Keep the cores in windows, but record both core and flanks in owners.
    void cover(unsigned strand, std::uint16_t first, std::uint16_t last, std::uint16_t id) {
        auto* data = owners[strand].data();
        marked[strand].push_back({first, std::uint16_t(last + 1)});
        std::fill(data + first, data + last + 1, id);
    }
    bool nearby(std::uint64_t position, Orientation orientation,
                std::vector<AlignmentWindow>& windows, std::size_t& used) {
        const auto bin = position >> config.winBinNbits;
        const auto strand = static_cast<unsigned>(orientation);
        const auto* map = owners[strand].data();
        const auto center = map[bin];
        if (center != vacant && windows[center].first_bin.value <= bin &&
            bin <= windows[center].last_bin_inclusive.value) return true;
        // A probe five bins to the left finds any anchor one to nine
        // bins to the left. Clamp at chromosome boundaries. A clamped
        // probe can also see the opposite flank, so check the core.
        const auto& side = sides[bin];
        auto left = map[side.probe_left], right = map[side.probe_right];
        if (left != vacant && windows[left].first_bin.value > bin) left = vacant;
        if (right != vacant && windows[right].last_bin_inclusive.value < bin) right = vacant;
        if (left == vacant && right == vacant) {
            if (!createWindow(bin, orientation, windows, used, false)) return false;
            cover(strand, side.first, side.last, used - 1);
        } else if (left == vacant) {
            windows[right].first_bin = BinId{bin};
            cover(strand, side.first, side.last, right);
        } else {
            auto last = side.last;
            if (right != vacant) {
                auto& merged = windows[right];
                merged.alive = false;
                windows[left].last_bin_inclusive = merged.last_bin_inclusive;
                last = sides[merged.last_bin_inclusive.value].last;
            } else {
                windows[left].last_bin_inclusive = BinId{bin};
            }
            cover(strand, side.first, last, left);
        }
        return true;
    }
    // Until a second window is created, one interval fully describes all
    // occupied bins. Materialize the owner map only when a new one is needed.
    bool firstWindowAnchor(std::uint64_t position, Orientation orientation,
                           std::vector<AlignmentWindow>& windows, std::size_t& used, bool early) {
        const auto bin = position >> config.winBinNbits;
        if (!used) return createWindow(bin, orientation, windows, used, false);
        auto& window = windows.front();
        const auto first = window.first_bin.value, last = window.last_bin_inclusive.value;
        if (orientation == window.orientation) {
            if (first <= bin && bin <= last) return true;
            const auto gap = bin < first ? first - bin : bin - last;
            if (gap <= config.winAnchorDistNbins && chromosome[bin].value == window.chromosome.value) {
                window.first_bin = BinId{std::min(bin, first)};
                window.last_bin_inclusive = BinId{std::max(bin, last)};
                return true;
            }
        }
        const auto strand = static_cast<unsigned>(window.orientation);
        if (!createWindow(bin, orientation, windows, used, !early)) return false;
        if (early) {
            cover(strand, sides[first].first, sides[last].last, 0);
            cover(static_cast<unsigned>(orientation), sides[bin].first, sides[bin].last, 1);
        } else paint(strand, first, last + 1, 0);
        return true;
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
        return createWindow(bin, orientation, windows, used, true);
    }
    bool createWindow(std::uint64_t bin, Orientation orientation,
                      std::vector<AlignmentWindow>& windows, std::size_t& used, bool mark) {
        // Reaching the final configured slot signals the algorithmic stop before emission.
        if (used + 1 >= config.alignWindowsPerReadNmax) return false;
        if (used == windows.size()) {
            windows.emplace_back();
            windows.back().seeds.swap(spare_seeds[used]);
        }
        auto& window = windows[used];
        window.seeds.clear();
        window.id = WindowId{used};
        window.chromosome = chromosome[bin];
        window.orientation = orientation;
        window.first_bin = window.last_bin_inclusive = BinId{bin};
        window.alive = true;
        window.minimum_recordable_length = 0;
        window.last_anchor.reset();
        if (mark) paint(static_cast<unsigned>(orientation), bin, bin + 1, used);
        ++used;
        return true;
    }
    void flank(AlignmentWindow& window, bool mark, bool early) {
        if (early) {
            window.first_bin = BinId{sides[window.first_bin.value].first};
            window.last_bin_inclusive = BinId{sides[window.last_bin_inclusive.value].last};
            return;
        }
        const auto strand = static_cast<unsigned>(window.orientation);
        auto first = window.first_bin.value, last = window.last_bin_inclusive.value;
        unsigned distance = 0;
        while (first && distance < config.winFlankNbins &&
               chromosome[first - 1].value == window.chromosome.value) { --first; ++distance; }
        if (mark) paint(strand, first, window.first_bin.value, window.id.value);
        distance = 0;
        while (last + 1 < config.winBinN && distance < config.winFlankNbins &&
               chromosome[last + 1].value == window.chromosome.value) { ++last; ++distance; }
        if (mark) paint(strand, window.last_bin_inclusive.value + 1, last + 1, window.id.value);
        window.first_bin = BinId{first};
        window.last_bin_inclusive = BinId{last};
    }
    // Unique anchors on distinct mates survive replacement independently. When both belong to one
    // window, projection determines its full seed list.
    bool placeUniquePair(const SeedBatch& batch, std::vector<AlignmentWindow>& windows, bool early) {
        const auto& a = batch.seeds[0];
        const auto& b = batch.seeds[1];
        if (a.mate == b.mate || a.multiplicity.value != 1 || b.multiplicity.value != 1 ||
            a.multiplicity.precision != CountPrecision::Exact || b.multiplicity.precision != CountPrecision::Exact ||
            !config.winAnchorMultimapNmax || config.seedPerWindowNmax < 2) return false;
        std::array<SeedHitBlock, 2> blocks;
        Orientation strand;
        if (!batch.occurrences->uniquePairBlocks(a.occurrences, b.occurrences, blocks, strand) ||
            blocks[0].mate == blocks[1].mate) return false;
        auto first = blocks[0].genome_start.value >> config.winBinNbits;
        auto last = blocks[1].genome_start.value >> config.winBinNbits;
        if (last < first) std::swap(first, last);
        if (last - first > config.winAnchorDistNbins || chromosome[first].value != chromosome[last].value) return false;

        std::size_t used = 0;
        if (!createWindow(first, strand, windows, used, false)) return false;
        shrink(windows, used);
        auto& window = windows.front();
        window.last_bin_inclusive = BinId{last};
        flank(window, false, early);
        // Reverse-strand projections can put R2 first. Preserve ties as in distribute().
        const unsigned start = blocks[1].read_start.value < blocks[0].read_start.value;
        for (unsigned i : {start, start ^ 1u}) {
            const auto& block = blocks[i];
            window.seeds.push_back({block.read_start, block.genome_start, block.length, 1, true, block.mate, {}});
        }
        return true;
    }
    bool distribute(const SeedHitBlock& block, Orientation orientation, const Seed& seed,
                    std::uint64_t read_length, std::vector<AlignmentWindow>& windows, bool single_window) {
        const auto id = single_window ? 0 :
            owners[static_cast<unsigned>(orientation)][block.genome_start.value >> config.winBinNbits];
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
    struct CachedBlock { SeedHitBlock block; Orientation orientation; };
    // A stopped anchor stream covers a prefix. Replay the full stream for distribution.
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
private:
    WorkspaceIdentity identity_;
};

class KrinonWindowBuilder final : public IWindowBuilder {
public:
    explicit KrinonWindowBuilder(ReferenceLease reference) : reference_(std::move(reference)) {}
    std::string_view backendId() const noexcept override { return "krinon-window-v1"; }
    Status validateSeedContract(const SeedDeliveryContract& contract, const WindowConfig&) const override {
        if (contract.strategy == SeedContract::Star2711bEquivalent &&
            contract.exact_multiplicity && contract.complete_occurrences && contract.known_junction_projection &&
            contract.hit_schema_version == 1) return std::monostate{};
        return Failure{ErrorKind::Config, Stage::Window, {}, 1, "window requires complete occurrences"};
    }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WindowConfig& config,
        const ReferenceView& reference, const CompatibilityLimits&, const WorkspaceBudget&) const override {
        return std::unique_ptr<StageWorkspace>(std::make_unique<WindowWorkspace>(reference, config));
    }
    Status build(const MappingRead& read, const SeedBatch& seeds, const ReferenceView& reference,
        const WindowConfig&, StageWorkspace& workspace, WindowBatch& out) const override {
        auto& scratch = static_cast<WindowWorkspace&>(workspace);
        scratch.reset();
        out.generation = reference.generation;
        out.markers = seeds.markers;
        if (seeds.markers.normal_early_stop) { scratch.shrink(out.windows, 0); return std::monostate{}; }
        std::size_t used = 0;
        // Both mates use the same oriented genomic bins. Filtering projected
        // starts leaves the original block order and mate IDs intact.
#ifdef KRINON_KEEP_PAIRED_WINDOWS
        const bool use_intervals = read.mates.size() == 1;
#else
        constexpr bool use_intervals = true;
#endif
        const bool early = use_intervals && !scratch.sides.empty();
#ifndef KRINON_KEEP_PAIRED_WINDOW_VISITS
        if (use_intervals && read.mates.size() == 2 && seeds.seeds.size() == 2 &&
            scratch.placeUniquePair(seeds, out.windows, early)) return std::monostate{};
#endif
        scratch.cached_blocks.clear();
        scratch.cached_ranges.clear();
        for (const auto& seed : seeds.seeds) {
            if (seed.multiplicity.value > scratch.config.winAnchorMultimapNmax) continue;
            const auto first = scratch.cached_blocks.size();
            bool complete = true;
            auto status = seeds.occurrences->visitBlocks(seed.occurrences,
                [&](const SeedHitBlock& block, Orientation strand) {
                    scratch.cached_blocks.push_back({block, strand});
                    complete = use_intervals && used < 2
                        ? scratch.firstWindowAnchor(block.genome_start.value, strand, out.windows, used, early)
                        : early ? scratch.nearby(block.genome_start.value, strand, out.windows, used)
                        : scratch.anchor(block.genome_start.value, strand, out.windows, used);
                    return complete;
                });
            if (std::holds_alternative<Failure>(status)) return status;
            scratch.cached_ranges.push_back({first, scratch.cached_blocks.size(), complete});
        }
        scratch.shrink(out.windows, used);
        const bool use_interval = use_intervals && used < 2;
        for (auto& window : out.windows) if (window.alive) scratch.flank(window, !use_interval, early);
        SeedBlockInterval interval;
        if (use_interval && used) {
            const auto& window = out.windows.front();
            const auto bits = scratch.config.winBinNbits;
            interval = {window.first_bin.value << bits,
                        ((window.last_bin_inclusive.value + 1) << bits) - 1, window.orientation};
        }
        // Distribution reads stable owner bins. Borrow them after anchoring and flank extension
        // for the duration of each synchronous visit.
        SeedBlockSelection selection{{std::span<const std::uint16_t>(scratch.owners[0]),
            std::span<const std::uint16_t>(scratch.owners[1])}, scratch.config.winBinNbits, vacant};
        std::optional<SeedBlockRegions> regions;
        if (use_intervals && !use_interval && selection.bin_shift <= SeedBlockRegions::shift &&
            scratch.cached_ranges.size() < seeds.seeds.size()) {
            regions.emplace();
            for (const auto& window : out.windows) if (window.alive)
                regions->mark(window.first_bin.value, window.last_bin_inclusive.value,
                              selection.bin_shift, window.orientation);
            selection.regions = &*regions;
        }
        std::size_t range_index = 0;
        for (const auto& seed : seeds.seeds) {
            const auto distribute = [&](const SeedHitBlock& block, Orientation strand) {
                // A complete anchor range is inside the sole window by construction.
                // Uncached visits filter each projected start before this callback.
                const auto keep = scratch.distribute(block, strand, seed, read.budget.legacy_Lread,
                                                     out.windows, use_interval);
                if (!keep) {
                    out.markers.legacy_map_marker = legacy_marker::window_full_of_anchors;
                    out.markers.normal_early_stop = true;
                }
                return keep;
            };
            const WindowWorkspace::CachedRange* cached = nullptr;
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
                auto status = use_interval
                    ? seeds.occurrences->visitIntervalBlocks(seed.occurrences, interval, distribute)
                    : seeds.occurrences->visitSelectedBlocks(seed.occurrences, selection, distribute);
                if (std::holds_alternative<Failure>(status)) return status;
            }
            if (out.markers.normal_early_stop) { scratch.shrink(out.windows, 0); break; }
        }
        return std::monostate{};
    }
private:
    ReferenceLease reference_;
};

} // namespace

Result<std::shared_ptr<const IWindowBuilder>> makeKrinonWindowBuilder(ReferenceLease reference) {
    return std::shared_ptr<const IWindowBuilder>(std::make_shared<KrinonWindowBuilder>(std::move(reference)));
}

} // namespace krinon::star2711b
