#pragma once

#include "sa_delivery.hpp"

namespace krinon::star2711b {

// Presence only: a set bit still goes through the window's authoritative owner
// lookup. Incomplete/invalid metadata falls back to ordinary label selection.
struct NativeSeedBlockSelection {
    SeedBlockSelection fallback;
    std::array<std::span<const std::uint64_t>, 2> presence{};
    bool includes(GenomeOffset start, Orientation orientation) const noexcept {
        const auto strand = static_cast<unsigned>(orientation);
        if (strand >= 2 || fallback.bin_shift >= 64)
            return fallback.includes(start, orientation);
        const auto labels = fallback.labels[strand];
        const auto bin = start.value >> fallback.bin_shift;
        const auto words = labels.size() / 64 + (labels.size() % 64 != 0);
        if (labels.empty() || bin >= labels.size() || presence[strand].size() != words)
            return fallback.includes(start, orientation);
        return (presence[strand][bin / 64] & (std::uint64_t{1} << (bin % 64))) != 0;
    }
};

// Validation belongs to preparation, not to each projected block. Both
// strands must be complete for this fast view; otherwise preserve generic
// per-strand fallback behavior, including a valid side beside an invalid side.
class PreparedNativeSeedBlockSelection {
public:
    struct Valid {
        std::array<const std::uint64_t*, 2> words;
        std::array<std::size_t, 2> bins;
        unsigned shift;
        bool includes(GenomeOffset start, Orientation orientation) const noexcept {
            const auto strand = static_cast<unsigned>(orientation);
            if (strand >= 2) return true;
            const auto bin = start.value >> shift;
            if (bin >= bins[strand]) return true;
            return (words[strand][bin / 64] & (std::uint64_t{1} << (bin % 64))) != 0;
        }
    };
    explicit PreparedNativeSeedBlockSelection(NativeSeedBlockSelection selection)
        : original_(selection), valid_{{selection.presence[0].data(), selection.presence[1].data()},
            {selection.fallback.labels[0].size(), selection.fallback.labels[1].size()},
            selection.fallback.bin_shift}, usable_(valid_.shift < 64) {
        for (unsigned strand = 0; strand < 2; ++strand) {
            const auto bins = valid_.bins[strand];
            usable_ &= bins != 0 && selection.presence[strand].size() == bins / 64 + (bins % 64 != 0);
        }
    }
    bool usable() const noexcept { return usable_; }
    const Valid& valid() const noexcept { return valid_; }
    const NativeSeedBlockSelection& original() const noexcept { return original_; }
    // Convenient oracle adapter; production dispatches usable() once per visit.
    bool includes(GenomeOffset start, Orientation orientation) const noexcept {
        return usable_ ? valid_.includes(start, orientation) : original_.includes(start, orientation);
    }
private:
    NativeSeedBlockSelection original_;
    Valid valid_;
    bool usable_;
};

// Immutable borrowed native layout. It owns nothing and is never stored in a
// workspace. Suffix sources and explicit cursor snapshots keep their own leases.
struct SuffixSeedNativeView {
    const SuffixArrayIndex* index = nullptr;
    const GenomeReferenceData* reference = nullptr;
    std::span<const SuffixSeedPiece> pieces;
    std::uint64_t read_length = 0;
    bool revert_strand = false;

    template<class Callback>
    Status visitBlocks(OccurrenceHandle handle, const Callback& callback) const {
        struct All { bool includes(GenomeOffset, Orientation) const noexcept { return true; } };
        return visitSelectedBlocks(handle, All{}, callback);
    }
    template<class Callback>
    Status visitSelectedBlocks(OccurrenceHandle handle, const PreparedNativeSeedBlockSelection& selection,
                               const Callback& callback) const {
        if (selection.usable()) return visitSelectedBlocks(handle, selection.valid(), callback);
        return visitSelectedBlocks(handle, selection.original(), callback);
    }
    template<class Selection, class Callback>
    Status visitSelectedBlocks(OccurrenceHandle handle, const Selection& selection,
                               const Callback& callback) const {
        if (index->suffixArray().bitWidth() == 33) return walk<33>(handle, selection, callback);
        return walk<0>(handle, selection, callback);
    }
private:
    template<unsigned Width, class Selection, class Callback>
    [[gnu::noinline]] Status walk(OccurrenceHandle handle, Selection selection, Callback callback) const {
        // Copy before invoking consumers: aliased read/workspace mutation cannot
        // force reloads of the borrowed view's immutable metadata on each rank.
        const auto read_length = this->read_length;
        const auto revert_strand = this->revert_strand;
        const auto* reference = this->reference;
        const auto overhang = reference->sjdbOverhang();
        const auto stride = 2 * overhang + 1;
        const auto* junctions = reference->junctions().data();
        const auto piece = pieces[handle.set.value];
        if (handle.set.value + 1 < pieces.size())
            index->suffixArray().prefetchRank(pieces[handle.set.value + 1].sa_begin);
        const auto real = reference->storage().forward.size();
        const auto synthetic = reference->synthetic().size();
        const auto combined = real + synthetic;
        const auto forward_synthetic = 2 * real + 40;
        const auto reverse_synthetic = forward_synthetic + synthetic + 20;
        const auto real_end = 2 * real + 20;
        const auto reverse_origin = real_end - piece.length;
        const auto mate = piece.fragment == 0 ? MateId::First : MateId::Second;
        auto reader = index->suffixArray().reader<Width>(piece.sa_begin);
        for (auto rank = piece.sa_begin; rank <= piece.sa_end; ++rank) {
            const auto position = reader.next();
            std::uint64_t start = 0;
            std::uint8_t strand = 0;
            if (position < real_end) {
                strand = position >= real;
                start = position + std::uint64_t(strand) * (reverse_origin - 2 * position);
            } else {
                std::uint64_t offset = 0;
                if (position < reverse_synthetic) offset = real + position - forward_synthetic;
                else { offset = position - reverse_synthetic; strand = 1; }
                start = strand == 0 ? offset : combined - (piece.length + offset);
            }
            const auto orientation = Orientation(strand ^ piece.direction ^ revert_strand);
            const auto read_start = piece.direction != strand ?
                read_length - (piece.length + piece.read_start) : piece.read_start;
            if (start < real) {
                if (!selection.includes(GenomeOffset{start}, orientation)) continue;
                const SeedHitBlock block{ReadOffset{read_start}, GenomeOffset{start}, piece.length, mate, {}};
                if (!callback(block, orientation)) break;
            } else {
                const auto synthetic_offset = start - real;
                const auto within = synthetic_offset % stride;
                if (within >= overhang || within + piece.length <= overhang) continue;
                const auto& junction = junctions[synthetic_offset / stride];
                const auto donor_length = overhang - within;
                const auto donor = GenomeOffset{junction.donor_sequence_begin.value + within};
                if (selection.includes(donor, orientation)) {
                    const SeedHitBlock block{ReadOffset{read_start}, donor, donor_length, mate, junction.id};
                    if (!callback(block, orientation)) break;
                }
                const auto acceptor = junction.acceptor_sequence_begin;
                if (selection.includes(acceptor, orientation)) {
                    const SeedHitBlock block{ReadOffset{read_start + donor_length}, acceptor,
                        piece.length - donor_length, mate, junction.id};
                    if (!callback(block, orientation)) break;
                }
            }
        }
        return std::monostate{};
    }
};

} // namespace krinon::star2711b
