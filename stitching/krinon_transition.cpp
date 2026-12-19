#include "krinon_state.hpp"

#include <algorithm>
#include <cassert>

namespace krinon::star2711b::krinon_stitch {

std::uint64_t hashSegment(const Segment& segment) {
    std::uint64_t value = 0;
    for (auto part : {segment.read, segment.genome, segment.length, segment.junction,
            std::uint64_t(segment.mate), std::uint64_t(segment.following.code),
            std::uint64_t(segment.following.annotation), std::uint64_t(segment.following.strand),
            segment.following.left, segment.following.right}) mix(value, part);
    return value;
}

std::uint64_t HistoryPool::append(std::uint64_t parent, const Segment& segment) {
    // A bounded direct walk never compares histories across paths.
    if (!intern) {
        nodes.push_back({parent, segment, 0});
        return nodes.size() - 1;
    }
    auto hash = hashSegment(segment);
    mix(hash, parent);
    // A common exon can close many consecutive parent paths in a dense
    // junction window. Spread those ids across the table before probing;
    // equality still compares both the parent and the complete segment.
    hash *= 0x9e3779b97f4a7c15ULL;
    hash ^= hash >> 32;
    auto position = hash & (slots.size() - 1);
    while (slots[position].generation == generation) {
        const auto id = slots[position].node;
        const auto& node = nodes[id];
        if (node.hash == hash && node.parent == parent && node.segment == segment) return id;
        position = (position + 1) & (slots.size() - 1);
    }
    const auto id = nodes.size();
    nodes.push_back({parent, segment, hash});
    slots[position] = {generation, id};
    if (nodes.size() * 2 > slots.size()) {
        slots.assign(slots.size() * 2, {});
        for (std::uint64_t i = 0; i < nodes.size(); ++i) {
            auto target = nodes[i].hash & (slots.size() - 1);
            while (slots[target].generation == generation) target = (target + 1) & (slots.size() - 1);
            slots[target] = {generation, i};
        }
    }
    return id;
}

void HistoryPool::unpack(const PathState& state, std::array<Segment, block_capacity>& out) const {
    auto position = state.blocks - 1;
    out[position] = state.last;
    for (auto id = state.history; id != absent; id = nodes[id].parent)
        out[--position] = nodes[id].segment;
}

std::uint64_t hashPath(const PathState& p) {
    auto hash = hashSegment(p.last);
    for (auto v : {p.history, p.first_read, p.first_genome, p.read_end, p.genome_end,
                   std::uint64_t(p.first_seed), std::uint64_t(p.last_seed), std::uint64_t(p.blocks),
                   std::uint64_t(p.score), p.counts.matches, p.counts.mismatches,
                   p.counts.gaps, p.counts.gap_bases, p.counts.deletions, p.counts.deletion_bases,
                   p.counts.insertions, p.counts.insertion_bases, p.counts.unique, p.counts.anchors}) mix(hash, v);
    return hash;
}

PathState initialPath(const AlignmentWindow& window, std::uint32_t i) {
    const auto& seed = window.seeds[i];
    PathState path;
    path.last = {seed.read_start.value, seed.genome_start.value, seed.length,
                 seed.sjdb.encoded(), static_cast<unsigned>(seed.mate), {}};
    path.first_read = path.last.read;
    path.first_genome = path.last.genome;
    path.read_end = path.last.read + path.last.length - 1;
    path.genome_end = path.last.genome + path.last.length - 1;
    path.first_seed = path.last_seed = i;
    path.blocks = 1;
    path.score = static_cast<Score>(seed.length);
    path.counts.matches = seed.length;
    path.counts.unique = seed.repeat_count == 1;
    path.counts.anchors = seed.anchor || window.last_anchor == i;
    return path;
}

namespace {
Counts subtractCounts(const Counts& a, const Counts& b) {
    return {a.matches - b.matches, a.mismatches - b.mismatches, a.gaps - b.gaps,
        a.gap_bases - b.gap_bases, a.deletions - b.deletions, a.deletion_bases - b.deletion_bases,
        a.insertions - b.insertions, a.insertion_bases - b.insertion_bases,
        a.unique - b.unique, a.anchors - b.anchors};
}
void addCounts(Counts& a, const Counts& b) {
    a.matches += b.matches; a.mismatches += b.mismatches;
    a.gaps += b.gaps; a.gap_bases += b.gap_bases;
    a.deletions += b.deletions; a.deletion_bases += b.deletion_bases;
    a.insertions += b.insertions; a.insertion_bases += b.insertion_bases;
    a.unique += b.unique; a.anchors += b.anchors;
}
}

SeedPort StitchGraph::port(std::uint64_t read, std::uint64_t genome, bool end) {
    // 10 read bits cover the existing 650-base compatibility limit. Reserve
    // the high bit for exact, coordinate-only fallback nodes on larger inputs.
    if (read < 1024 && genome < (1ULL << 52))
        return {(genome << 11) | (read << 1) | std::uint64_t(end)};
    for (std::uint64_t i = 0; i < overflow_nodes.size(); ++i) {
        const auto& node = overflow_nodes[i];
        if (node.read == read && node.genome == genome && node.end == end)
            return {(1ULL << 63) | (i << 1) | std::uint64_t(end)};
    }
    const auto i = overflow_nodes.size();
    overflow_nodes.push_back({read, genome, end});
    return {(1ULL << 63) | (i << 1) | std::uint64_t(end)};
}

std::uint64_t StitchGraph::seed(const PathState& path) {
    const auto edge = exons.size();
    exons.push_back({port(path.last.read, path.last.genome, false),
                     port(path.read_end + 1, path.genome_end + 1, true), path.last, absent, path.score,
                     path.counts, path.read_end, path.genome_end});
    return edge;
}

GraphStep StitchGraph::record(const PathState& from, const PathState& to,
    std::uint64_t predecessor, const WindowSeed& target, const HistoryPool& histories, std::uint64_t target_exon) {
    GraphStep step{exons.size(), absent, to.last_seed};
#ifndef NDEBUG
    step.context = hashPath(from);
#endif
    const auto delta = subtractCounts(to.counts, from.counts);
    const auto end_port = target_exon == absent ? port(to.read_end + 1, to.genome_end + 1, true) : exons[target_exon].to;
    if (from.blocks == to.blocks) {
        exons.push_back({exons[predecessor].from, end_port, to.last,
            predecessor, to.score - from.score, delta, to.read_end, to.genome_end});
    } else {
        std::array<Segment, block_capacity> segments;
        histories.unpack(to, segments);
        const auto& former = segments[to.blocks - 2];
        // Target seed credit is carried by S_j -> E_j, exactly once. Connector
        // corrections may be negative; unsigned counter deltas use modular
        // arithmetic, just like the existing match-count adjustments.
        Counts seed_credit;
        seed_credit.matches = target.length;
        seed_credit.unique = delta.unique;
        seed_credit.anchors = delta.anchors;
        step.connector = connectors.size();
        const auto start_port = target_exon == absent ? port(target.read_start.value, target.genome_start.value, false) : exons[target_exon].from;
        connectors.push_back({exons[predecessor].to, start_port, former.following,
            former, to.last, subtractCounts(delta, seed_credit),
            to.score - from.score - static_cast<Score>(target.length)});
        exons.push_back({start_port, end_port, to.last, absent,
            static_cast<Score>(target.length), seed_credit, to.read_end, to.genome_end});
    }
    return step;
}

GraphStep StitchGraph::rebase(const PathState& from, std::uint64_t prototype_length,
    const GraphStep& prototype, std::uint64_t predecessor) {
    // Copy before appending: either vector may reallocate until its workspace
    // is configured with the fixed-capacity buffers.
    auto exon = exons[prototype.exon];
    GraphStep result{exons.size(), absent, prototype.target_seed};
#ifndef NDEBUG
    result.context = hashPath(from);
#endif
    if (prototype.connector != absent) {
        auto connection = connectors[prototype.connector];
        const auto adjusted_length = from.last.length + connection.former.length - prototype_length;
        auto following = connection.former.following;
        if (following.code == -2) {
            following.left = from.last.following.left;
            following.right = from.last.following.right;
        }
        connection.former = from.last;
        connection.former.length = adjusted_length;
        connection.former.following = following;
        result.connector = connectors.size();
        connectors.push_back(connection);
    } else {
        const auto adjusted_length = from.last.length + exon.segment.length - prototype_length;
        const auto mate = exon.segment.mate;
        const auto junction = exon.segment.junction;
        exon.segment = from.last;
        exon.segment.length = adjusted_length;
        exon.segment.mate = mate;
        exon.segment.junction = junction;
        exon.segment.following.annotation = 0;
        exon.segment.following.strand = 0;
        exon.from = exons[predecessor].from;
        exon.predecessor = predecessor;
    }
    exons.push_back(exon);
    return result;
}

PathState StitchGraph::follow(const PathState& from, const GraphStep& step, HistoryPool& histories) const {
    assert(step.context == hashPath(from));
    auto result = from;
    const auto& exon = exons[step.exon];
    if (step.connector != absent) {
        const auto& connection = connectors[step.connector];
        result.history = histories.append(from.history, connection.former);
        ++result.blocks;
        result.score += connection.score;
        addCounts(result.counts, connection.added);
    }
    result.last = exon.segment;
    result.last_seed = step.target_seed;
    result.read_end = exon.read_end;
    result.genome_end = exon.genome_end;
    result.score += exon.score;
    addCounts(result.counts, exon.added);
    return result;
}

ExtensionCache::Entry& ExtensionCache::slot(const ExtensionKey& key) {
    std::uint64_t hash = 0;
    for (auto part : {key.read, key.genome, key.length, key.previous_length, key.previous_mismatches,
                     std::uint64_t(key.step), std::uint64_t(key.forced)}) mix(hash, part);
    return entries[hash % entries.size()];
}

Extension TransitionEngine::extend(const ExtensionKey& key) {
    auto& entry = extensions.slot(key);
    if (entry.generation == extensions.generation && entry.key == key) {
        if (extensions.collect_stats) ++extensions.hits;
        return entry.value;
    }
    if (extensions.collect_stats) ++extensions.misses;
    const auto result = extendUncached(key);
    entry = {extensions.generation, key, result};
    return result;
}

Extension TransitionEngine::extendUncached(const ExtensionKey& key) const {
    Extension result;
    Score score = 0;
    std::uint64_t matches = 0, mismatches = 0;
    const auto maximum = read.budget.mismatch_limit;
    const auto fraction = settings.common.outFilterMismatchNoverLmax;
    int traversed = 0;
    for (; traversed < static_cast<int>(key.length); ++traversed) {
        const auto displacement = key.step * traversed;
        const auto g = key.genome + displacement;
        if (g == absent || genome[g] == BaseCode::GenomePadding) {
            if (key.forced) result = {0, 0, maximum + 1, -999999999, true};
            break;
        }
        const auto base = sequence[key.read + displacement];
        if (base == BaseCode::MateSpacer) break;
        if (static_cast<unsigned>(base) > 3 || static_cast<unsigned>(genome[g]) > 3) continue;
        if (base == genome[g]) {
            ++matches;
            ++score;
            if (!key.forced && score > result.score &&
                mismatches + key.previous_mismatches <= std::min(
                    fraction * double(key.previous_length + traversed + 1), double(maximum)))
                result = {std::uint64_t(traversed + 1), matches, mismatches, score, true};
        } else {
            if (!key.forced && mismatches + key.previous_mismatches >= std::min(
                    fraction * double(key.previous_length + key.length), double(maximum))) break;
            ++mismatches;
            --score;
        }
    }
    if (key.forced && !result.performed && traversed > 0)
        result = {std::uint64_t(traversed), matches, mismatches, score, true};
    return result;
}

Geometry geometry(const WindowSeed& first, const WindowSeed& second) {
    Geometry result{second.read_start.value, second.genome_start.value, second.length};
    if (first.mate != second.mate) return result;
    const auto read_end = first.read_start.value + first.length - 1;
    const auto genome_end = first.genome_start.value + first.length - 1;
    result.covered = second.read_start.value + second.length - 1 <= read_end ||
                     second.genome_start.value + second.length - 1 <= genome_end;
    if (result.read <= read_end) {
        const auto overlap = read_end + 1 - result.read;
        result.read += overlap;
        result.genome += overlap;
        result.length -= overlap;
    }
    result.read_gap = static_cast<int>(result.read - read_end - 1);
    result.genome_gap = static_cast<int>(result.genome - genome_end - 1);
    return result;
}

void TransitionEngine::append(PathState& path, const Segment& segment) {
    path.history = histories.append(path.history, path.last);
    path.last = segment;
    ++path.blocks;
}

bool TransitionEngine::join(const PathState& from, std::uint32_t next,
                            const Geometry& relation, PathState& to, TailDomain* domain) {
    if (domain) *domain = {};
    if (from.blocks == block_capacity || relation.covered) return false;
    // A zero diagonal shift creates no junction. STAR's short-read search
    // leaves this connection to extension, even for touching seeds.
    // A cross-mate geometry also has zero gaps, but still needs crossMate().
    const auto& seed = window.seeds[next];
    const auto mate = static_cast<unsigned>(seed.mate);
    if (!settings.join_collinear_seeds && from.last.mate == mate && relation.read_gap == relation.genome_gap)
        return false;
    to = from;
    const auto junction = seed.sjdb.encoded();
    if (junction != absent && from.last.junction == junction && from.last.mate == mate &&
        seed.read_start.value == from.read_end + 1 && from.genome_end + 1 < seed.genome_start.value) {
        const auto& annotated = reference.junctions()[junction];
        if (annotated.motif == Motif::Noncanonical) {
            if (seed.length <= annotated.shift_right) return false;
            if (from.last.length <= annotated.shift_left) {
                if (domain) domain->maximum = annotated.shift_left;
                return false;
            }
            if (domain) domain->minimum = annotated.shift_left + 1;
        }
        to.last.following = {static_cast<int>(annotated.motif), 1, static_cast<unsigned>(annotated.strand),
                             annotated.shift_left, annotated.shift_right};
        append(to, {seed.read_start.value, seed.genome_start.value, seed.length, junction, mate, {}});
        to.counts.matches += seed.length;
        to.score += static_cast<Score>(seed.length) + settings.score.sjdbScore;
    } else {
        to.last.following.annotation = 0;
        to.last.following.strand = 0;
        if (from.last.mate == mate) {
            const SegmentTransitionKey key{from.last_seed, next, to.last};
            auto& cached = transitions.slot(key);
            if (domain || cached.generation != transitions.generation || !(cached.key == key)) {
                if (transitions.collect_stats) ++transitions.misses;
                auto delta = to;
                delta.counts = {};
                delta.score = 0;
                SegmentTransition value;
                if (!sameMate(delta, seed, relation, value.former, value.opens_block, domain)) {
#ifndef KRINON_RETRY_FAILED_JOINS
                    // The two seed IDs fix the end coordinates and geometry.
                    // sameMate sees only that geometry, the keyed open tail,
                    // and zero local counts. A prefix over budget below is
                    // different: it cannot disqualify any other prefix.
                    if (transitions.cache_failures && !domain) {
                        cached.generation = transitions.generation;
                        cached.key = key;
                        cached.value.failed = true;
                    }
#endif
                    return false;
                }
                value.latter = delta.last;
                value.added = delta.counts;
                value.score = delta.score;
                cached = {transitions.generation, key, value};
            } else {
                if (transitions.collect_stats) ++transitions.hits;
#ifndef KRINON_RETRY_FAILED_JOINS
                if (cached.value.failed) return false;
#endif
            }
            const auto& delta = cached.value;
            if (from.counts.mismatches + delta.added.mismatches > read.budget.mismatch_limit)
                return false;
            to.score += delta.score;
            to.counts.matches += delta.added.matches;
            to.counts.mismatches += delta.added.mismatches;
            to.counts.gaps += delta.added.gaps;
            to.counts.gap_bases += delta.added.gap_bases;
            to.counts.deletions += delta.added.deletions;
            to.counts.deletion_bases += delta.added.deletion_bases;
            to.counts.insertions += delta.added.insertions;
            to.counts.insertion_bases += delta.added.insertion_bases;
            if (delta.opens_block) { to.last = delta.former; append(to, delta.latter); }
            else to.last = delta.latter;
        } else if (!crossMate(to, seed)) return false;
    }
    to.last.mate = mate;
    to.last.junction = junction;
    to.read_end = seed.read_start.value + seed.length - 1;
    to.genome_end = seed.genome_start.value + seed.length - 1;
    to.last_seed = next;
    to.counts.unique += seed.repeat_count == 1;
    to.counts.anchors += seed.anchor || window.last_anchor == next;
    return true;
}

// The first 32 positions of the shorter gap must be aligned on one
// of the two diagonals, regardless of the selected split or tail length.
static unsigned forcedMismatches(const BaseCode* one, const BaseCode* left, const BaseCode* right) {
    unsigned count = 0;
    for (unsigned i = 0; i < 32; ++i) {
        const auto x = unsigned(one[i]), a = unsigned(left[i]), b = unsigned(right[i]);
        count += ((x | a | b) < 4) & (x != a) & (x != b);
    }
    return count;
}

bool TransitionEngine::sameMate(PathState& path, const WindowSeed& seed, const Geometry& relation,
                                Segment& completed, bool& opens_block, TailDomain* domain) {
    const auto& options = settings.common;
    const auto& scores = settings.score;
    const auto read_end = path.read_end, genome_end = path.genome_end;
    const auto next_end = seed.read_start.value + seed.length - 1;
    const auto read_gap = relation.read_gap, genome_gap = relation.genome_gap;
    const auto acceptor_end = relation.genome - read_gap - 1;
    auto matches = relation.length;
    std::uint64_t mismatches = 0, deletion = 0, insertion = 0;
    Score delta = static_cast<Score>(relation.length);
    int split = 0, motif = 999;
    const auto canonical = [](BaseCode base) { return static_cast<unsigned>(base) < 4; };
    const auto r = [&](int offset) { return sequence[read_end + offset]; };
    const auto donor = [&](int offset) { return genome[genome_end + offset]; };
    const auto acceptor = [&](int offset) { return genome[acceptor_end + offset]; };

    // join() dispatches across the mate spacer separately. Both seed
    // endpoints, and thus the intervening bases, belong to this mate.
    // Cacheable local failures must use the full read mismatch limit.
#ifdef KRINON_KEEP_PAIRED_TRANSITIONS
    const bool fast_same_mate = read.mates.size() == 1;
#else
    constexpr bool fast_same_mate = true;
#endif
    if (fast_same_mate && read_gap >= 32 && genome_gap >= 32) {
        const auto* q = sequence.data() + read_end + 1;
        const auto* g = genome.data() + genome_end + 1;
        const auto errors = genome_gap >= read_gap
            ? forcedMismatches(q, g, g + (genome_gap - read_gap))
            : forcedMismatches(g, q, q + (read_gap - genome_gap));
        if (errors > read.budget.mismatch_limit) return false;
    }
    if (genome_gap == read_gap) {
        for (int offset = 1; offset <= read_gap; ++offset) {
            if (!canonical(donor(offset)) || !canonical(r(offset))) continue;
            if (donor(offset) == r(offset)) { ++delta; ++matches; }
            else { --delta; ++mismatches; }
        }
    } else if (genome_gap > read_gap) {
        deletion = genome_gap - read_gap;
        if (options.alignIntronMax && deletion > options.alignIntronMax) return false;
        int scan = 1, displacement_score = 0;
        do {
            --scan;
            if (r(scan) != acceptor(scan) && canonical(acceptor(scan)) && r(scan) == donor(scan))
                --displacement_score;
        } while (displacement_score + scores.scoreStitchSJshift >= 0 && int(path.last.length) + scan > 1);

        // If the left scan stopped only at the tail boundary, a longer
        // exon can expose a better split. Otherwise its left limit is fixed.
        if (domain && displacement_score + scores.scoreStitchSJshift >= 0)
            domain->maximum = path.last.length;
        Score best = -999999, selected_penalty = 0;
        displacement_score = 0;
        do {
            displacement_score += (r(scan) == donor(scan) && r(scan) != acceptor(scan));
            displacement_score -= (r(scan) != donor(scan) && r(scan) == acceptor(scan));
            int code = -1;
            Score penalty = 0;
            if (deletion >= options.alignIntronMin) {
                code = spliceMotif(donor(scan + 1), donor(scan + 2), acceptor(scan - 1), acceptor(scan));
                penalty = code == 0 ? scores.scoreGapNoncan : code <= 2 ? 0 :
                          code <= 4 ? scores.scoreGapGCAG : scores.scoreGapATAC;
            }
            const auto candidate = displacement_score + penalty;
            if (candidate > best) { best = candidate; split = scan; motif = code; selected_penalty = penalty; }
            ++scan;
        } while (scan < int(next_end) - int(read_end));

        if (domain) {
            domain->minimum = split < 0 ? std::uint64_t(1 - split) : 1;
            // Preserve even unusual configurations near the legacy score
            // sentinel; removing a prefix also changes its score offset.
            if (best <= -999999 + std::int64_t(read.budget.legacy_Lread))
                domain->minimum = domain->maximum = path.last.length;
        }
        std::uint64_t left = 0, right = 0;
        while (genome_end + split >= left && donor(split - int(left)) == acceptor(split - int(left)) &&
               canonical(donor(split - int(left))) && left <= 255) ++left;
        while (genome_end + right + split + 1 < genome.size() &&
               donor(split + int(right) + 1) == acceptor(split + int(right) + 1) &&
               canonical(donor(split + int(right) + 1)) && right <= 255) ++right;
        if (motif <= 0) {
            split -= left;
            if (int(path.last.length) + split < 1) {
                if (domain) domain->maximum = std::min(domain->maximum, std::uint64_t(-split));
                return false;
            }
            if (domain && split < 0) domain->minimum = std::max(domain->minimum, std::uint64_t(1 - split));
            right += left;
            left = 0;
        }
#ifdef KRINON_SCALAR_SPLICE_RECOUNT
        constexpr bool legacy_recount = true;
#else
        constexpr bool legacy_recount = false;
#endif
        // Reassigned positions outside the gap already had a match.
        // For V valid gap positions and E mismatches in the whole affected
        // range, the net gains are V-E matches and V-2E score points.
        const auto lo = std::min(1, split + 1), hi = std::max(read_gap, split);
        if (fast_same_mate && hi >= lo && !legacy_recount) {
            int valid = 0, errors = 0;
            int offset = lo;
            for (; offset <= hi; ++offset) {
                const auto q = r(offset), base = offset <= split ? donor(offset) : acceptor(offset);
                const bool usable = canonical(q) && canonical(base);
                valid += usable && offset >= 1 && offset <= read_gap;
                errors += usable && base != q;
            }
            mismatches = errors;
            if (path.counts.mismatches + mismatches > read.budget.mismatch_limit) return false;
            matches += valid - errors;
            delta += valid - 2 * errors;
        } else {
            for (int offset = std::min(1, split + 1); offset <= std::max(read_gap, split); ++offset) {
                const auto base = offset <= split ? donor(offset) : acceptor(offset);
                if (!canonical(base) || !canonical(r(offset))) continue;
                if (base == r(offset)) {
                    if (offset >= 1 && offset <= read_gap) { ++delta; ++matches; }
                } else {
                    --delta;
                    ++mismatches;
                    if (offset < 1 || offset > read_gap) { --delta; --matches; }
                }
            }
        }
        const auto start = genome_end + split + 1, end = acceptor_end + split;
        const auto junctions = reference.junctions();
        const auto found = settings.junction_filter && !settings.junction_filter->mayContain(start, end)
            ? junctions.end()
            : std::lower_bound(junctions.begin(), junctions.end(), std::pair{start, end},
            [](const SjdbEntry& entry, const auto& coordinates) {
                return std::pair{entry.lookup_intron.begin.value, entry.lookup_intron.end.value - 1} < coordinates;
            });
        const bool annotated = found != junctions.end() && found->lookup_intron.begin.value == start &&
                               found->lookup_intron.end.value - 1 == end;
        if (annotated) {
            motif = static_cast<int>(found->motif);
            if (motif == 0) {
                if (relation.length <= found->shift_left) return false;
                if (path.last.length <= found->shift_left) {
                    if (domain) domain->maximum = std::min(domain->maximum, std::uint64_t(found->shift_left));
                    return false;
                }
                if (domain) domain->minimum = std::max(domain->minimum, std::uint64_t(found->shift_left) + 1);
                split += found->shift_left;
                if (read_end + split >= next_end) return false;
                left = found->shift_left;
                right = found->shift_right;
            }
            path.last.following.annotation = 1;
            path.last.following.strand = static_cast<unsigned>(found->strand);
            delta += scores.sjdbScore;
        } else {
            if (deletion >= options.alignIntronMin) delta += scores.scoreGap + selected_penalty;
            else { delta += static_cast<Score>(deletion * scores.scoreDelBase + scores.scoreDelOpen); motif = -1; }
            path.last.following.strand = motif > 0 ? 2 - motif % 2 : 0;
        }
        path.last.following.code = motif;
        path.last.following.left = left;
        path.last.following.right = right;
    } else {
        insertion = read_gap - genome_gap;
        if (genome_gap < 0) delta += genome_gap;
        else if (genome_gap > 0) {
            Score current = 0, best = 0;
            for (int offset = 1; offset <= genome_gap; ++offset) {
                if (canonical(donor(offset))) {
                    current += r(offset) == donor(offset) ? 1 : -1;
                    current += sequence[read_end + insertion + offset] == donor(offset) ? -1 : 1;
                }
                if (current > best || (current == best && options.insertion_flush_right)) {
                    best = current;
                    split = offset;
                }
            }
            for (int offset = 1; offset <= genome_gap; ++offset) {
                const auto base = sequence[read_end + offset + (offset <= split ? 0 : insertion)];
                if (!canonical(donor(offset)) || !canonical(base)) continue;
                if (base == donor(offset)) { ++delta; ++matches; }
                else { --delta; ++mismatches; }
            }
        }
        if (options.insertion_flush_right) {
            const auto limit = int(next_end) - int(read_end) - int(insertion);
            while (split < limit && r(split + 1) == donor(split + 1) && donor(split + 1) != BaseCode::N) ++split;
            if (split == limit) return false;
        }
        delta += static_cast<Score>(insertion * scores.scoreInsBase + scores.scoreInsOpen);
        motif = -2;
    }
    if (path.counts.mismatches + mismatches > read.budget.mismatch_limit ||
        // No boundary is created by an ungapped merge. The legacy 999 motif
        // sentinel must not send this case through a splice-motif filter.
        !(genome_gap == read_gap || motif < 0 ||
          (motif < 7 && mismatches <= std::uint64_t(options.alignSJstitchMismatchNmax[(motif + 1) / 2]))))
        return false;
    path.counts.matches += matches;
    path.counts.mismatches += mismatches;
    path.score += delta;
    if (deletion >= options.alignIntronMin) { path.counts.gaps += deletion != 0; path.counts.gap_bases += deletion; }
    else { path.counts.deletions += deletion != 0; path.counts.deletion_bases += deletion; }
    if (!deletion && !insertion) path.last.length += next_end - read_end;
    else {
        path.last.length += split;
        Segment next;
        next.length = next_end - read_end - split - insertion;
        next.read = read_end + split + insertion + 1;
        next.genome = deletion ? acceptor_end + split + 1 : genome_end + split + 1;
        if (insertion) {
            ++path.counts.insertions;
            path.counts.insertion_bases += insertion;
            path.last.following.code = -2;
            path.last.following.annotation = 0;
        }
        completed = path.last;
        opens_block = true;
        path.last = next;
    }
    return true;
}

bool TransitionEngine::crossMate(PathState& path, const WindowSeed& seed) {
    const auto start = seed.genome_start.value;
    if (!(start + path.first_read + settings.protrusion >= path.first_genome || path.first_genome < path.first_read))
        return false;
    if (settings.mate_gap && start > path.last.genome + path.last.length + settings.mate_gap) return false;
    path.score += static_cast<Score>(seed.length);
    const auto consume = [&](const Extension& extension) {
        path.score += extension.score;
        path.counts.matches += extension.matches;
        path.counts.mismatches += extension.mismatches;
    };
    const auto right = extend({path.read_end + 1, path.genome_end + 1, 650, path.counts.matches,
                              path.counts.mismatches, 1, settings.force[path.last.mate][1]});
    if (right.performed) { consume(right); path.last.length += right.length; }
    Segment next{seed.read_start.value, start, seed.length, seed.sjdb.encoded(), static_cast<unsigned>(seed.mate), {}};
    path.counts.matches += seed.length;
    const auto forced = settings.force[next.mate][1];
    const auto length = forced ? 650 : start - path.first_genome + path.first_read;
    const auto left = extend({next.read - 1, start - 1, length, path.counts.matches, path.counts.mismatches, -1, forced});
    if (left.performed) {
        consume(left);
        next.read -= left.length;
        next.genome -= left.length;
        next.length += left.length;
    }
    path.last.following.code = -3;
    path.last.following.annotation = 0;
    append(path, next);
    return true;
}

} // namespace krinon::star2711b::krinon_stitch
