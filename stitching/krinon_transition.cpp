#include "krinon_state.hpp"

#include <algorithm>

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
    auto hash = hashSegment(segment);
    mix(hash, parent);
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

ExtensionCache::Entry& ExtensionCache::slot(const ExtensionKey& key) {
    std::uint64_t hash = 0;
    for (auto part : {key.read, key.genome, key.length, key.previous_length, key.previous_mismatches,
                     std::uint64_t(key.step), std::uint64_t(key.forced)}) mix(hash, part);
    return entries[hash % entries.size()];
}

Extension TransitionEngine::extend(const ExtensionKey& key) {
    auto& entry = extensions.slot(key);
    if (entry.generation == extensions.generation && entry.key == key) return entry.value;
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
    entry = {extensions.generation, key, result};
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
                            const Geometry& relation, PathState& to) {
    if (from.blocks == block_capacity || relation.covered) return false;
    const auto& seed = window.seeds[next];
    to = from;
    const auto junction = seed.sjdb.encoded();
    const auto mate = static_cast<unsigned>(seed.mate);
    if (junction != absent && from.last.junction == junction && from.last.mate == mate &&
        seed.read_start.value == from.read_end + 1 && from.genome_end + 1 < seed.genome_start.value) {
        const auto& annotated = reference.junctions()[junction];
        if (annotated.motif == Motif::Noncanonical &&
            (seed.length <= annotated.shift_right || from.last.length <= annotated.shift_left)) return false;
        to.last.following = {static_cast<int>(annotated.motif), 1, static_cast<unsigned>(annotated.strand),
                             annotated.shift_left, annotated.shift_right};
        append(to, {seed.read_start.value, seed.genome_start.value, seed.length, junction, mate, {}});
        to.counts.matches += seed.length;
        to.score += static_cast<Score>(seed.length) + settings.score.sjdbScore;
    } else {
        to.last.following.annotation = 0;
        to.last.following.strand = 0;
        if (from.last.mate == mate) {
            const SegmentTransitionKey key{from.last_seed, next, from.last.length};
            auto& cached = transitions.slot(key);
            if (cached.generation != transitions.generation || !(cached.key == key)) {
                auto delta = to;
                delta.counts = {};
                delta.score = 0;
                SegmentTransition value;
                value.accepted = sameMate(delta, seed, relation, value.former, value.opens_block);
                value.latter = delta.last;
                value.added = delta.counts;
                value.score = delta.score;
                cached = {transitions.generation, key, value};
            }
            const auto& delta = cached.value;
            if (!delta.accepted || from.counts.mismatches + delta.added.mismatches > read.budget.mismatch_limit)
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

bool TransitionEngine::sameMate(PathState& path, const WindowSeed& seed, const Geometry& relation,
                                Segment& completed, bool& opens_block) {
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

        Score best = -999999, selected_penalty = 0;
        displacement_score = 0;
        do {
            displacement_score += (r(scan) == donor(scan) && r(scan) != acceptor(scan));
            displacement_score -= (r(scan) != donor(scan) && r(scan) == acceptor(scan));
            int code = -1;
            Score penalty = 0;
            if (deletion >= options.alignIntronMin) {
                const std::array<unsigned, 4> bases{static_cast<unsigned>(donor(scan + 1)),
                    static_cast<unsigned>(donor(scan + 2)), static_cast<unsigned>(acceptor(scan - 1)),
                    static_cast<unsigned>(acceptor(scan))};
                constexpr std::array<std::array<unsigned, 4>, 6> motifs{{
                    {2,3,0,2}, {1,3,0,1}, {2,1,0,2}, {1,3,2,1}, {0,3,0,1}, {2,3,0,3}}};
                code = 0;
                for (unsigned i = 0; i < motifs.size(); ++i)
                    if (bases == motifs[i]) { code = i + 1; break; }
                penalty = code == 0 ? scores.scoreGapNoncan : code <= 2 ? 0 :
                          code <= 4 ? scores.scoreGapGCAG : scores.scoreGapATAC;
            }
            const auto candidate = displacement_score + penalty;
            if (candidate > best) { best = candidate; split = scan; motif = code; selected_penalty = penalty; }
            ++scan;
        } while (scan < int(next_end) - int(read_end));

        std::uint64_t left = 0, right = 0;
        while (genome_end + split >= left && donor(split - int(left)) == acceptor(split - int(left)) &&
               canonical(donor(split - int(left))) && left <= 255) ++left;
        while (genome_end + right + split + 1 < genome.size() &&
               donor(split + int(right) + 1) == acceptor(split + int(right) + 1) &&
               canonical(donor(split + int(right) + 1)) && right <= 255) ++right;
        if (motif <= 0) {
            split -= left;
            if (int(path.last.length) + split < 1) return false;
            right += left;
            left = 0;
        }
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
        const auto start = genome_end + split + 1, end = acceptor_end + split;
        const auto junctions = reference.junctions();
        const auto found = std::lower_bound(junctions.begin(), junctions.end(), std::pair{start, end},
            [](const SjdbEntry& entry, const auto& coordinates) {
                return std::pair{entry.lookup_intron.begin.value, entry.lookup_intron.end.value - 1} < coordinates;
            });
        const bool annotated = found != junctions.end() && found->lookup_intron.begin.value == start &&
                               found->lookup_intron.end.value - 1 == end;
        if (annotated) {
            motif = static_cast<int>(found->motif);
            if (motif == 0) {
                if (relation.length <= found->shift_left || path.last.length <= found->shift_left) return false;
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
        !(motif < 0 || (motif < 7 && mismatches <= std::uint64_t(options.alignSJstitchMismatchNmax[(motif + 1) / 2]))))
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
