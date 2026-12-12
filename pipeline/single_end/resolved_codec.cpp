#include "resolved_codec.hpp"
#include <algorithm>
#include <type_traits>
namespace krinon::star2711b::resolved_detail {
namespace {
struct Writer {
    std::span<std::byte> bytes;
    std::size_t n = 0;
    bool ok = true;
    template <class T> void integer(T v) {
        using U = std::make_unsigned_t<T>;
        auto u = static_cast<U>(v);
        if (sizeof(T) > bytes.size() - n) {
            ok = false;
            return;
        }
        for (unsigned i = 0; i < sizeof(T); ++i)
            bytes[n++] = std::byte((u >> (8 * i)) & 255);
    }
    void u64(std::uint64_t v) { integer(v); }
    void u8(std::uint8_t v) { integer(v); }
    template <class T> void id(T v) { u64(v.value); }
    template <class T> void enumeration(T v) { u8(static_cast<std::uint8_t>(v)); }
    template <class T> void optionalId(const std::optional<T> &v) {
        u8(v.has_value());
        if (v)
            id(*v);
    }
};
struct Reader {
    std::span<const std::byte> bytes;
    std::size_t n = 0;
    bool ok = true;
    template <class T> T integer() {
        using U = std::make_unsigned_t<T>;
        U v = 0;
        if (sizeof(T) > bytes.size() - n) {
            ok = false;
            return 0;
        }
        for (unsigned i = 0; i < sizeof(T); ++i)
            v |= U(std::to_integer<unsigned>(bytes[n++])) << (8 * i);
        return static_cast<T>(v);
    }
    std::uint64_t u64() { return integer<std::uint64_t>(); }
    std::uint8_t u8() { return integer<std::uint8_t>(); }
    template <class T> void id(T &v) { v.value = u64(); }
    template <class T> void enumeration(T &v) {
        const auto x = u8();
        unsigned maximum = 0;
        if constexpr (std::is_same_v<T, Orientation> || std::is_same_v<T, MateId>)
            maximum = 1;
        else if constexpr (std::is_same_v<T, Strand> || std::is_same_v<T, MappingClass>)
            maximum = 2;
        else if constexpr (std::is_same_v<T, Motif>)
            maximum = 6;
        else if constexpr (std::is_same_v<T, BoundaryKind>)
            maximum = 3;
        else if constexpr (std::is_same_v<T, UnmappedReason>)
            maximum = 4;
        if (x > maximum)
            ok = false;
        v = static_cast<T>(x);
    }
    template <class T> void optionalId(std::optional<T> &v) {
        const auto present = u8();
        if (present > 1)
            ok = false;
        if (present) {
            T x{};
            id(x);
            v = x;
        } else
            v.reset();
    }
    template <class T> void count(std::vector<T> &v, std::size_t maximum) {
        const auto count = u64();
        if (count > maximum || count > bytes.size() - n) {
            ok = false;
            return;
        }
        v.resize(count);
    }
};
void metrics(Writer &w, const AlignmentMetrics &m) {
    w.integer(m.score);
    w.u64(m.matches);
    w.u64(m.mismatches);
    w.u64(m.mapped_length);
    w.u64(m.extension_length);
    w.u64(m.gap_count);
    w.u64(m.gap_bases);
    w.u64(m.deletion_count);
    w.u64(m.deletion_bases);
    w.u64(m.insertion_count);
    w.u64(m.insertion_bases);
    w.u64(m.unique_seeds);
    w.u64(m.anchor_seeds);
    for (auto v : m.intron_motif_counts)
        w.u64(v);
    w.enumeration(m.motif_strand);
    w.u8(m.has_splice);
}
void metrics(Reader &r, AlignmentMetrics &m) {
    m.score = r.integer<Score>();
    m.matches = r.u64();
    m.mismatches = r.u64();
    m.mapped_length = r.u64();
    m.extension_length = r.u64();
    m.gap_count = r.u64();
    m.gap_bases = r.u64();
    m.deletion_count = r.u64();
    m.deletion_bases = r.u64();
    m.insertion_count = r.u64();
    m.insertion_bases = r.u64();
    m.unique_seeds = r.u64();
    m.anchor_seeds = r.u64();
    for (auto &v : m.intron_motif_counts)
        v = r.u64();
    r.enumeration(m.motif_strand);
    const auto splice = r.u8();
    if (splice > 1)
        r.ok = false;
    m.has_splice = splice;
}
void candidate(Writer &w, const AlignmentCandidate &a, std::size_t mapped) {
    w.u64(mapped);
    w.id(a.window);
    w.id(a.chromosome);
    w.enumeration(a.orientation);
    w.enumeration(a.original_read_orientation);
    w.u8(a.single_mate.has_value());
    if (a.single_mate)
        w.enumeration(*a.single_mate);
    w.id(a.read_start);
    w.id(a.original_read_start);
    w.u64(a.read_length);
    w.id(a.genome_start);
    w.u64(a.genome_length);
    w.u64(a.chromosome_start);
    w.u64(a.blocks.size());
    for (const auto &b : a.blocks) {
        w.id(b.read_start);
        w.id(b.genome_start);
        w.u64(b.length);
        w.enumeration(b.mate);
        w.optionalId(b.sjdb);
        if (!w.ok)
            return;
    }
    w.u64(a.boundaries.size());
    for (const auto &b : a.boundaries) {
        w.enumeration(b.kind);
        w.enumeration(b.motif);
        w.u8(b.annotation);
        w.enumeration(b.strand);
        w.u64(b.shift_left);
        w.u64(b.shift_right);
        if (!w.ok)
            return;
    }
    metrics(w, a.metrics);
    if (!w.ok)
        return;
}
void candidate(Reader &r, AlignmentCandidate &a) {
    r.id(a.id);
    r.id(a.window);
    r.id(a.chromosome);
    r.enumeration(a.orientation);
    r.enumeration(a.original_read_orientation);
    const auto present = r.u8();
    if (present > 1)
        r.ok = false;
    if (present) {
        MateId mate{};
        r.enumeration(mate);
        a.single_mate = mate;
    }
    r.id(a.read_start);
    r.id(a.original_read_start);
    a.read_length = r.u64();
    r.id(a.genome_start);
    a.genome_length = r.u64();
    a.chromosome_start = r.u64();
    r.count(a.blocks, 20);
    if (!r.ok)
        return;
    for (auto &b : a.blocks) {
        r.id(b.read_start);
        r.id(b.genome_start);
        b.length = r.u64();
        r.enumeration(b.mate);
        r.optionalId(b.sjdb);
    }
    r.count(a.boundaries, 19);
    if (!r.ok)
        return;
    for (auto &b : a.boundaries) {
        r.enumeration(b.kind);
        r.enumeration(b.motif);
        b.annotation = r.u8();
        r.enumeration(b.strand);
        b.shift_left = r.u64();
        b.shift_right = r.u64();
    }
    metrics(r, a.metrics);
    if (!r.ok)
        return;
    if ((!a.blocks.empty() && a.boundaries.size() + 1 != a.blocks.size()) ||
        (a.blocks.empty() && !a.boundaries.empty()))
        r.ok = false;
}
} // namespace
Resolved::Resolved() {
    candidates.candidates.reserve(max_candidates);
    selection.ordered.reserve(10);
    for (auto &a : spare) {
        a.blocks.reserve(20);
        a.boundaries.reserve(19);
    }
}
void Resolved::reset() {
    for (std::size_t i = 0; i < candidates.candidates.size(); ++i) {
        if (candidates.candidates[i].blocks.capacity())
            candidates.candidates[i].blocks.swap(spare[i].blocks);
        if (candidates.candidates[i].boundaries.capacity())
            candidates.candidates[i].boundaries.swap(spare[i].boundaries);
    }
    candidates.candidates.clear();
    candidates.best.reset();
    candidates.markers = {};
    selection.ordered.clear();
    selection.best.reset();
}
Encoded encode(const CandidateSet &c, const SelectionResult &s, const FilterDecision &d,
               std::span<std::byte> bytes) {
    if (!c.markers.diagnostics.empty() || c.markers.normal_early_stop || c.markers.legacy_map_marker)
        return {0, EncodeReason::Diagnostics, 0};
    if (s.ordered.size() > 10)
        return {0, EncodeReason::Limit, 0};
    std::array<std::uint64_t, max_candidates> ids{};
    std::size_t n = 0;
    bool invalid = false, limit = false;
    auto add = [&](CandidateId id) {
        if (id.value >= c.candidates.size() || c.candidates[id.value].id.value != id.value) {
            invalid = true;
            return;
        }
        for (std::size_t i = 0; i < n; ++i)
            if (ids[i] == id.value)
                return;
        if (n == ids.size()) {
            limit = true;
            return;
        }
        ids[n++] = id.value;
    };
    for (const auto &x : s.ordered)
        add(x.candidate);
    if (c.best)
        add(*c.best);
    if (s.best)
        add(*s.best);
    if (invalid)
        return {0, EncodeReason::Invalid, 0};
    if (limit)
        return {0, EncodeReason::Limit, n};
    auto mapped = [&](CandidateId id) {
        return std::size_t(std::find(ids.begin(), ids.begin() + n, id.value) - ids.begin());
    };
    for (std::size_t i = 0; i < n; ++i) {
        const auto &a = c.candidates[ids[i]];
        if (a.blocks.size() > 20 || a.boundaries.size() > 19)
            return {0, EncodeReason::Limit, n};
        if ((a.blocks.empty() && !a.boundaries.empty()) ||
            (!a.blocks.empty() && a.boundaries.size() + 1 != a.blocks.size()))
            return {0, EncodeReason::Invalid, n};
    }
    Writer w{bytes};
    w.integer<std::uint32_t>(0x31525352);
    w.id(c.generation);
    w.u8(c.best.has_value());
    if (c.best)
        w.u64(mapped(*c.best));
    w.u64(n);
    for (std::size_t i = 0; i < n; ++i)
        candidate(w, c.candidates[ids[i]], i);
    w.u64(s.ordered.size());
    for (const auto &x : s.ordered) {
        w.u64(mapped(x.candidate));
        w.u8(x.primary);
        w.id(x.original_read_start);
        w.u64(x.chromosome_relative_start);
    }
    w.u8(s.best.has_value());
    if (s.best)
        w.u64(mapped(*s.best));
    w.integer(s.best_score);
    w.u64(s.candidate_count);
    w.u8(s.normalized_coordinates_valid);
    w.enumeration(d.mapping);
    w.enumeration(d.reason);
    w.integer<std::int32_t>(d.legacy_unmap_type);
    return w.ok ? Encoded{w.n, EncodeReason::Success, n} : Encoded{0, EncodeReason::Limit, n};
}
bool decode(std::span<const std::byte> bytes, Resolved &out) {
    if (bytes.size() > max_value_bytes)
        return false;
    out.reset();
    Reader r{bytes};
    if (r.integer<std::uint32_t>() != 0x31525352)
        return false;
    auto &c = out.candidates;
    auto &s = out.selection;
    r.id(c.generation);
    r.optionalId(c.best);
    r.count(c.candidates, max_candidates);
    if (!r.ok)
        return false;
    for (std::size_t i = 0; i < c.candidates.size(); ++i) {
        c.candidates[i].blocks.swap(out.spare[i].blocks);
        c.candidates[i].boundaries.swap(out.spare[i].boundaries);
        candidate(r, c.candidates[i]);
        if (!r.ok || c.candidates[i].id.value != i)
            return false;
    }
    r.count(s.ordered, 10);
    if (!r.ok)
        return false;
    for (auto &x : s.ordered) {
        r.id(x.candidate);
        const auto p = r.u8();
        if (p > 1)
            r.ok = false;
        x.primary = p;
        r.id(x.original_read_start);
        x.chromosome_relative_start = r.u64();
        if (x.candidate.value >= c.candidates.size())
            r.ok = false;
    }
    r.optionalId(s.best);
    s.best_score = r.integer<Score>();
    s.candidate_count = r.u64();
    const auto normal = r.u8();
    if (normal > 1)
        r.ok = false;
    s.normalized_coordinates_valid = normal;
    r.enumeration(out.decision.mapping);
    r.enumeration(out.decision.reason);
    out.decision.legacy_unmap_type = r.integer<std::int32_t>();
    if (c.best && c.best->value >= c.candidates.size())
        r.ok = false;
    if (s.best && s.best->value >= c.candidates.size())
        r.ok = false;
    if (out.decision.legacy_unmap_type < -2 || out.decision.legacy_unmap_type > 3)
        r.ok = false;
    return r.ok && r.n == bytes.size();
}
} // namespace krinon::star2711b::resolved_detail
