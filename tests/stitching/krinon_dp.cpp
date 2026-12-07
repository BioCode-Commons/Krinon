#include "../../stitching/krinon_compact_direct.hpp"
#include "transition_oracle.hpp"
#include "../../stitching/krinon_stitch.hpp"
#include "../../stitching/krinon_state.hpp"
#include "../../stitching/krinon_match_run.hpp"
#include "../../stitching/single_stitch.hpp"
#include "../../stitching/paired_stitch.hpp"
#include "../../reference/genome.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../selection/star_select.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <thread>

using namespace krinon::star2711b;
namespace {
template<class T> T checked(Result<T> result) {
    if (const auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
    return std::get<T>(std::move(result));
}
void checked(Status result) {
    if (const auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
}
std::string snapshot(const CandidateSet& set) {
    std::ostringstream s;
    s << set.markers.normal_early_stop;for(const auto& d:set.markers.diagnostics)s<<':'<<int(d.level)<<':'<<int(d.stage)<<':'<<d.source<<':'<<d.line.value_or(UINT64_MAX)<<':'<<d.code<<':'<<d.message;
    s << set.markers.legacy_map_marker << ':' << (set.best ? set.best->value : UINT64_MAX);
    for (const auto& window : set.windows) {
        s << 'W' << window.window.value;
        for (const auto id : window.ordered) s << ',' << id.value;
    }
    for (const auto& c : set.candidates) {
        s << 'C' << c.id.value << ',' << c.window.value << ',' << c.chromosome.value << ',' << int(c.orientation)
          << ',' << int(c.original_read_orientation) << ',' << (c.single_mate ? int(*c.single_mate) : -1)
          << ',' << c.read_start.value << ',' << c.original_read_start.value << ',' << c.read_length
          << ',' << c.genome_start.value << ',' << c.genome_length;
        const auto& m = c.metrics;
        s << 'M' << m.score << ',' << m.matches << ',' << m.mismatches << ',' << m.mapped_length
          << ',' << m.extension_length << ',' << m.gap_count << ',' << m.gap_bases << ',' << m.deletion_count
          << ',' << m.deletion_bases << ',' << m.insertion_count << ',' << m.insertion_bases << ',' << m.unique_seeds
          << ',' << m.anchor_seeds << ',' << m.intron_motif_counts[0] << ',' << m.intron_motif_counts[1]
          << ',' << m.intron_motif_counts[2] << ',' << int(m.motif_strand) << ',' << m.has_splice;
        for (const auto& b : c.blocks) s << 'B' << b.read_start.value << ',' << b.genome_start.value << ',' << b.length
            << ',' << int(b.mate) << ',' << (b.sjdb ? b.sjdb->value : UINT64_MAX);
        for (const auto& b : c.boundaries) s << 'J' << int(b.kind) << ',' << int(b.motif) << ',' << int(b.annotation)
            << ',' << int(b.strand) << ',' << b.shift_left << ',' << b.shift_right;
    }
    return s.str();
}
WindowSeed seed(std::uint64_t read, std::uint64_t genome, std::uint64_t length, unsigned mate = 0) {
    return {{read}, {genome}, length, 1, true, static_cast<MateId>(mate), {}};
}
std::string reverseComplement(std::string sequence) {
    std::reverse(sequence.begin(), sequence.end());
    for (auto& base : sequence) base = base == 'A' ? 'T' : base == 'C' ? 'G' : base == 'G' ? 'C' : base == 'T' ? 'A' : base;
    return sequence;
}
void checkBound(const GenomeReferenceData& reference, const MappingRead& read,
    const AlignmentWindow& window, const ScoreConfig& score, const CandidateSet& candidates) {
    const auto bound = krinon_stitch::windowScoreBound(reference, read, window, std::max(0, score.sjdbScore));
    for (const auto& candidate : candidates.candidates) {
        if (candidate.metrics.score > bound.maximum || (candidate.single_mate &&
            candidate.metrics.score > bound.mates[static_cast<unsigned>(*candidate.single_mate)]))
            throw std::runtime_error("window score bound underestimates a completed path");
    }
    const auto stopped = krinon_stitch::windowScoreBound(reference, read, window,
        std::max(0, score.sjdbScore), bound.maximum);
    if (stopped.maximum < bound.maximum)
        throw std::runtime_error("early score-bound termination lost the threshold");
}

// Independent oracle: visit every available flank base, without threshold or
// remaining-length shortcuts, and retain the maximum prefix score.
std::int64_t fullFlankEndpointBound(const GenomeReferenceData& reference,
    const MappingRead& read, const AlignmentWindow& window, Score junction_bonus) {
    const bool reverse = (window.orientation == Orientation::Reverse) != read.revert_strand;
    const auto& query = read.encoded[reverse ? 2 : 0];
    const auto genome = reference.starGenome();
    const auto range = read.mates[0].combined_forward_interval;
    const auto begin = std::int64_t(reverse ? read.budget.legacy_Lread - range.end.value : range.begin.value);
    const auto end = std::int64_t(reverse ? read.budget.legacy_Lread - range.begin.value : range.end.value);
    std::int64_t left = std::numeric_limits<std::int64_t>::min();
    std::int64_t right = std::numeric_limits<std::int64_t>::min();
    for (const auto& piece : window.seeds) {
        for (const int direction : {-1, 1}) {
            auto r = std::int64_t(piece.read_start.value) + (direction < 0 ? -1 : std::int64_t(piece.length));
            auto g = std::int64_t(piece.genome_start.value) + (direction < 0 ? -1 : std::int64_t(piece.length));
            std::int64_t running = 0, peak = 0;
            while (r >= begin && r < end && g >= 0 && g < std::int64_t(genome.size())) {
                if (genome[g] == BaseCode::GenomePadding) break;
                if (static_cast<unsigned>(query[r]) < 4 && static_cast<unsigned>(genome[g]) < 4)
                    running += query[r] == genome[g] ? 1 : -1;
                peak = std::max(peak, running);
                r += direction;
                g += direction;
            }
            if (direction < 0) left = std::max(left, peak - std::int64_t(piece.read_start.value));
            else right = std::max(right, std::int64_t(piece.read_start.value + piece.length) + peak);
        }
    }
    // The legacy 20-block limit permits at most 19 positive junction rewards.
    return left + right + std::int64_t(std::min<std::size_t>(window.seeds.size() - 1, 19)) * junction_bonus;
}

void checkSingletonBounds() {
    struct Example {
        std::string query, genome;
        std::uint64_t start, genome_start, length;
        bool restricted_interval = false;
        bool require_conservative_early = false;
    };
    std::vector<Example> examples{
        {"AAAA", "AAAA", 0, 0, 4}, // Both empty flanks.
        {"AAAAAAAA", "AAAAAAAA", 0, 0, 2},
        {"AAAAAAAA", "AAAAAAAA", 6, 6, 2},
        {"AAAAAAAAAAAAA", "AAAACCAAACCAA", 6, 6, 1}, // Mismatch then recovery.
        {"AANAAAAANAAAA", "ANAAANAAAANA", 6, 6, 2}, // Query and reference ambiguity.
        {"AAAAAAAAAAAA", "AA#AAAAA#AAA", 5, 5, 2}, // Padding stops both flanks.
        {"AAAAAAAAAAAA", "#AAAAAAAAAAA", 1, 1, 1}, // Immediate left padding.
        {"AAAAAAAAAAAA", "AAAAAAAAAA#A", 9, 9, 1}, // Immediate right padding.
        {"AAAAAAAAAAAA", "AAA", 5, 0, 2}, // Left physical genome limit.
        {"AAAAAAAAAAAA", "AAA", 5, 1, 2}, // Right physical genome limit.
        {"AAAAAAAAAAAA", "AAAAAAAAAAAA", 4, 4, 2, true},
        {std::string(100, 'A'), std::string(50, 'C') + std::string(10, 'A') + std::string(40, 'C'),
            50, 50, 10, false, true},
        {std::string(100, 'A'), std::string(10, 'A') + std::string(90, 'C'),
            0, 0, 10, false, true},
    };
    std::mt19937 random(5102026);
    for (unsigned trial = 0; trial < 128; ++trial) {
        const std::uint64_t size = 8 + random() % 57;
        Example example{std::string(size, 'A'), std::string(size, 'A'), 0, 0, 0};
        for (auto& base : example.query) base = "ACGTN"[random() % 5];
        for (auto& base : example.genome) base = "ACGTN#"[random() % 6];
        example.start = example.genome_start = random() % size;
        example.length = 1 + random() % (size - example.start);
        // Seeds are canonical exact matches; only the surrounding flanks vary.
        for (std::uint64_t i = 0; i < example.length; ++i)
            example.query[example.start + i] = example.genome[example.genome_start + i] = "ACGT"[random() % 4];
        examples.push_back(std::move(example));
    }
    for (const auto& example : examples) {
        auto bases = std::make_shared<std::vector<BaseCode>>();
        for (const char base : example.genome)
            bases->push_back(base == '#' ? BaseCode::GenomePadding :
                base == 'N' ? BaseCode::N : static_cast<BaseCode>(std::string_view("ACGT").find(base)));
        auto storage = std::make_shared<GenomeStorage>();
        storage->metadata = {{{ChromosomeId{0}, "bound", GenomeOffset{0}, bases->size()}},
            GenomeOffset{bases->size()}, "singleton-bound-test"};
        storage->sequence_storage = bases;
        storage->forward = *bases;
        const GenomeReferenceData reference(storage, {}, {}, 0);
        for (unsigned orientation = 0; orientation < 2; ++orientation) {
            for (unsigned revert = 0; revert < 2; ++revert) {
                const bool reverse = bool(orientation) != bool(revert);
                auto prepared = prepareSingleFastq("@bound", reverse ? reverseComplement(example.query) : example.query,
                    std::string(example.query.size(), 'I'), 0);
                auto read = prepared.mapping.view();
                read.revert_strand = revert;
                if (example.restricted_interval) {
                    const std::uint64_t begin = 2, end = example.query.size() - 3;
                    read.mates[0].combined_forward_interval = reverse ?
                        ReadRange{{example.query.size() - end}, {example.query.size() - begin}} :
                        ReadRange{{begin}, {end}};
                }
                AlignmentWindow window{};
                window.orientation = orientation ? Orientation::Reverse : Orientation::Forward;
                window.seeds.push_back(seed(example.start, example.genome_start, example.length));
                const auto exact = fullFlankEndpointBound(reference, read, window, 7);
                const auto full = krinon_stitch::windowScoreBound(reference, read, window, 7);
                if (full.maximum != exact || full.mates[0] != exact || full.mates[1] != 0)
                    throw std::runtime_error("default singleton bound differs from full-flank oracle");
                const auto check = [&](std::int64_t threshold) {
                    const auto bound = krinon_stitch::windowScoreBound(reference, read, window, 7, threshold);
                    if (bound.maximum < exact || bound.mates[0] < exact ||
                        (threshold <= exact && bound.maximum < threshold) ||
                        (threshold > exact && (bound.maximum >= threshold ||
                            bound.mates[0] != bound.maximum || bound.mates[1] != 0)))
                        throw std::runtime_error("finite singleton bound violates oracle/threshold contract");
                };
                for (std::int64_t threshold = -1; threshold <= std::int64_t(example.query.size()) + 2; ++threshold)
                    check(threshold);
                check(std::numeric_limits<std::int64_t>::max() - 1);
                check(std::numeric_limits<std::int64_t>::min());
                if (example.require_conservative_early) {
                    const auto threshold = std::int64_t(example.query.size());
                    const auto bound = krinon_stitch::windowScoreBound(reference, read, window, 0, threshold);
                    // A result strictly above the exact peak proves that this
                    // fixture actually returned an unfinished-flank upper bound.
                    if (!(exact < bound.maximum && bound.maximum < threshold))
                        throw std::runtime_error("mismatch fixture did not take conservative early return");
                }
            }
        }
    }
}

void checkMultiSeedBounds() {
    struct Example {
        std::string query, genome;
        std::vector<WindowSeed> seeds;
        bool restricted_interval = false;
        bool require_conservative_early = false;
    };
    const auto bad = std::string(50, 'C') + std::string(10, 'A') + std::string(40, 'C');
    std::vector<Example> examples{
        {"AAAA", "AAAA", {seed(0, 0, 4), seed(0, 0, 4)}},
        {"AAAAAAAAAAAA", "AAAAAAAAAAAA", {seed(2, 2, 5), seed(4, 4, 4), seed(4, 4, 4)}},
        {"AANAAAAANAAAA", "ANAAANAAAANA", {seed(3, 3, 2), seed(6, 6, 2)}},
        {"AAAAAAAAAAAA", "AA#AAAAA#AAA", {seed(3, 3, 2), seed(5, 5, 2)}},
        {"AAAAAAAAAAAA", "AAA", {seed(3, 0, 1), seed(8, 2, 1)}},
        {"AAAAAAAAAAAA", "AAAAAAAAAAAA", {seed(3, 3, 2), seed(6, 6, 2)}, true},
        // In both passes, the first locus returns a conservative value below
        // the cutoff. The later perfect locus must still win at equality.
        {std::string(100, 'A'), bad + "#" + std::string(100, 'A'),
            {seed(50, 50, 10), seed(50, 151, 10)}},
        // Observable unfinished-flank bounds: left pass, then right pass.
        {std::string(100, 'A'), bad, {seed(50, 50, 10), seed(50, 50, 10)}, false, true},
        {std::string(100, 'A'), std::string(10, 'A') + std::string(90, 'C'),
            {seed(0, 0, 10), seed(0, 0, 10)}, false, true},
        {std::string(16, 'A'), std::string(16, 'A'), std::vector<WindowSeed>(24, seed(6, 6, 2))},
    };
    std::mt19937 random(7102026);
    for (unsigned trial = 0; trial < 96; ++trial) {
        const std::uint64_t size = 16 + random() % 49;
        Example example{std::string(size, 'A'), std::string(size, 'A'), {}};
        for (auto& base : example.query) base = "ACGTN"[random() % 5];
        for (auto& base : example.genome) base = "ACGTN#"[random() % 6];
        const unsigned count = 2 + random() % 5;
        for (unsigned i = 0; i < count; ++i) {
            const auto start = random() % size;
            const auto length = 1 + random() % std::min<std::uint64_t>(7, size - start);
            for (std::uint64_t j = start; j < start + length; ++j)
                example.query[j] = example.genome[j] = "ACGT"[random() % 4];
            example.seeds.push_back(seed(start, start, length));
        }
        examples.push_back(std::move(example));
    }
    for (const auto& example : examples) {
        auto bases = std::make_shared<std::vector<BaseCode>>();
        for (const char base : example.genome)
            bases->push_back(base == '#' ? BaseCode::GenomePadding :
                base == 'N' ? BaseCode::N : static_cast<BaseCode>(std::string_view("ACGT").find(base)));
        auto storage = std::make_shared<GenomeStorage>();
        storage->metadata = {{{ChromosomeId{0}, "bound", GenomeOffset{0}, bases->size()}},
            GenomeOffset{bases->size()}, "multiseed-bound-test"};
        storage->sequence_storage = bases;
        storage->forward = *bases;
        const GenomeReferenceData reference(storage, {}, {}, 0);
        for (unsigned orientation = 0; orientation < 2; ++orientation) {
            for (unsigned revert = 0; revert < 2; ++revert) {
                const bool reverse = bool(orientation) != bool(revert);
                auto prepared = prepareSingleFastq("@multiseed-bound",
                    reverse ? reverseComplement(example.query) : example.query, std::string(example.query.size(), 'I'), 0);
                auto read = prepared.mapping.view();
                read.revert_strand = revert;
                if (example.restricted_interval) {
                    const std::uint64_t begin = 2, end = example.query.size() - 3;
                    read.mates[0].combined_forward_interval = reverse ?
                        ReadRange{{example.query.size() - end}, {example.query.size() - begin}} : ReadRange{{begin}, {end}};
                }
                for (unsigned order = 0; order < 3; ++order) {
                    AlignmentWindow window{};
                    window.orientation = orientation ? Orientation::Reverse : Orientation::Forward;
                    window.seeds = example.seeds;
                    if (order == 1) std::reverse(window.seeds.begin(), window.seeds.end());
                    if (order == 2) std::rotate(window.seeds.begin(), window.seeds.begin() + 1, window.seeds.end());
                    for (const Score bonus : {0, 7, std::numeric_limits<Score>::max()}) {
                        const auto exact = fullFlankEndpointBound(reference, read, window, bonus);
                        const auto full = krinon_stitch::windowScoreBound(reference, read, window, bonus);
                        if (full.maximum != exact || full.mates[0] != exact || full.mates[1] != 0)
                            throw std::runtime_error("default multiseed bound differs from full endpoint oracle");
                        const auto check = [&](std::int64_t threshold) {
                            const auto bound = krinon_stitch::windowScoreBound(reference, read, window, bonus, threshold);
                            if (bound.maximum < exact || bound.mates[0] < exact ||
                                (threshold <= exact && bound.maximum < threshold) ||
                                (threshold > exact && (bound.maximum >= threshold ||
                                    bound.mates[0] != bound.maximum || bound.mates[1] != 0)))
                                throw std::runtime_error("finite multiseed bound violates endpoint/threshold contract");
                        };
                        for (const auto threshold : {exact - 1, exact, exact + 1,
                            std::numeric_limits<std::int64_t>::min(), std::int64_t{0},
                            std::numeric_limits<std::int64_t>::max() - 1}) check(threshold);
                        if (example.require_conservative_early) {
                            const auto reward = std::int64_t(std::min<std::size_t>(window.seeds.size() - 1, 19)) * bonus;
                            const auto threshold = std::int64_t(example.query.size()) + reward;
                            const auto bound = krinon_stitch::windowScoreBound(reference, read, window, bonus, threshold);
                            if (!(exact < bound.maximum && bound.maximum < threshold))
                                throw std::runtime_error("multiseed fixture did not return an unfinished-flank upper bound");
                        }
                    }
                }
            }
        }
    }
}

std::array<std::uint64_t,4> checkDomainCacheBypass(const GenomeReferenceData& reference, const std::string& text,
    const StitchCommonConfig& common, const ScoreConfig& score) {
    using namespace krinon_stitch;
    std::array<std::uint64_t,4> exception_facts{};
    for (const bool splice : {false, true}) {
        for (const bool reject : {false, true}) {
            auto query = splice ? text.substr(100, 20) + text.substr(180, 30) : text.substr(400, 40);
            if (!splice) query[20] = query[20] == 'A' ? 'C' : 'A';
            auto prepared = prepareSingleFastq("@domain-cache", query, std::string(query.size(), 'I'), 0);
            auto read = prepared.mapping.view();
            // Two prior mismatches plus one new gap mismatch for the merge.
            const std::uint64_t total_mismatches = splice ? 2 : 3;
            read.budget.mismatch_limit = total_mismatches - unsigned(reject);
            AlignmentWindow window{};
            window.seeds = splice ? std::vector<WindowSeed>{seed(10, 110, 10), seed(20, 180, 30)} :
                std::vector<WindowSeed>{seed(10, 410, 8), seed(22, 422, 8)};
            const Settings settings{common, score};
            HistoryPool histories;
            ExtensionCache extensions;
            TransitionCache transitions;
            histories.reset(); extensions.reset(); transitions.reset();
            TransitionEngine engine(reference, read, window, settings, histories, extensions, transitions);
            auto from = initialPath(window, 0);
            const Segment prior{0, splice ? 100ULL : 400ULL, 5, absent, 0, {-1, 0, 0, 0, 0}};
            from.history = histories.append(absent, prior);
            from.blocks = 2;
            from.first_read = prior.read;
            from.first_genome = prior.genome;
            from.score = 37;
            from.counts = {23, 2, 3, 19, 4, 11, 5, 13, 6, 7};
            from.last.following = {123, 1, 2, 99, 77};
            const auto relation = geometry(window.seeds[0], window.seeds[1]);
#ifndef NDEBUG
            if(!splice&&!reject){
                exception_facts=compactDirectExceptionSequenceForOracle(engine,from,1);
                std::cout<<"direct narrow production exception sequence fresh="<<exception_facts[0]<<" cached/recovered="<<exception_facts[1]<<" cached_budget_reject="<<exception_facts[2]<<" fresh_reject="<<exception_facts[3]<<'\n';
            }
#endif
            PathState direct, cold, warm;
            TailDomain domain;
            const auto hits = transitions.hits, misses = transitions.misses;
            const bool accepted = engine.join(from, 1, relation, direct, &domain);
            if (accepted == reject || transitions.hits != hits || transitions.misses != misses ||
                !domain.contains(from.last.length))
                throw std::runtime_error("domain fixture acceptance/cache isolation differs");
            if (engine.join(from, 1, relation, cold) != accepted || !(cold == direct) ||
                transitions.hits != hits || transitions.misses != misses + 1)
                throw std::runtime_error("domain call populated the cache or changed the cold result");
            if (engine.join(from, 1, relation, warm) != accepted || !(warm == direct) ||
                transitions.hits != hits + 1 || transitions.misses != misses + 1)
                throw std::runtime_error("normal warm transition stopped using its cache");
            PathState repeated;
            if (engine.join(from, 1, relation, repeated, &domain) != accepted || !(repeated == direct) ||
                transitions.hits != hits + 1 || transitions.misses != misses + 1)
                throw std::runtime_error("domain call changed a populated transition cache");
            if (engine.join(from, 1, relation, warm) != accepted || !(warm == direct) ||
                transitions.hits != hits + 2 || transitions.misses != misses + 1)
                throw std::runtime_error("domain call invalidated a normal warm transition");
            if (reject) {
                auto unchanged = from;
                unchanged.last.following.annotation = 0;
                unchanged.last.following.strand = 0;
                if (!(direct == unchanged))
                    throw std::runtime_error("rejected transition leaked boundary/count/history mutations");
                // The identical splice succeeds below with the budget restored;
                // its completed boundary must differ from this saved boundary.
                read.budget.mismatch_limit = total_mismatches;
                PathState recovered;
                if (!engine.join(from, 1, relation, recovered, &domain))
                    throw std::runtime_error("transition did not recover at cumulative mismatch equality");
                if (splice) {
                    std::array<Segment, block_capacity> segments;
                    if (recovered.blocks != 3) throw std::runtime_error("recovered splice did not open one block");
                    histories.unpack(recovered, segments);
                    if (segments[1].following == unchanged.last.following || segments[1].following.annotation != 1)
                        throw std::runtime_error("splice fixture did not exercise a boundary mutation before rejection");
                }
                continue;
            }
            auto expected_counts = from.counts;
            expected_counts.matches += splice ? 30 : 11;
            expected_counts.mismatches += splice ? 0 : 1;
            expected_counts.gaps += splice;
            expected_counts.gap_bases += splice ? 60 : 0;
            ++expected_counts.unique;
            ++expected_counts.anchors;
            if (!(direct.counts == expected_counts) || direct.score != from.score + (splice ? 30 + score.sjdbScore : 10) ||
                direct.blocks != (splice ? 3 : 2))
                throw std::runtime_error("direct transition lost or double-added cumulative counters/score");
            std::array<Segment, block_capacity> segments;
            histories.unpack(direct, segments);
            if (!(segments[0] == prior)) throw std::runtime_error("direct transition changed preceding history");
            if (splice) {
                if (segments[1].read != 10 || segments[1].genome != 110 || segments[1].length != 10 ||
                    segments[1].following.annotation != 1 || direct.last.read != 20 ||
                    direct.last.genome != 180 || direct.last.length != 30)
                    throw std::runtime_error("direct splice did not append exactly the completed segment");
            } else if (direct.history != from.history || direct.last.read != 10 ||
                direct.last.genome != 410 || direct.last.length != 20) {
                throw std::runtime_error("direct merge changed history or active segment geometry");
            }
        }
    }
    return exception_facts;
}

std::string selectedSnapshot(const MappingRead& read, const CandidateSet& candidates,
    const SelectionConfig& config, LegacyRandomState& random) {
    SelectionResult selected;
    checked(makeStarAlignmentSelector()->select(read, candidates, config, random, selected));
    std::ostringstream out;
    out << selected.best_score << ':' << selected.candidate_count << ':' << selected.normalized_coordinates_valid;
    const auto emit = [&](CandidateId id) {
        CandidateSet one{};
        one.candidates.push_back(candidates.candidates[id.value]);
        one.candidates.back().id = CandidateId{0};
        out << snapshot(one);
    };
    if (selected.best) emit(*selected.best);
    for (const auto& alignment : selected.ordered) {
        out << alignment.primary << ':' << alignment.original_read_start.value << ':'
            << alignment.chromosome_relative_start;
        emit(alignment.candidate);
    }
    return out.str();
}

void compareSelection(const MappingRead& read, const CandidateSet& a, const CandidateSet& b, Score range) {
    const auto diagnostics = [](const CandidateSet& set) {
        std::ostringstream out;
        out << set.markers.legacy_map_marker;
        for (const auto& d : set.markers.diagnostics)
            out << ':' << int(d.level) << ':' << int(d.stage) << ':' << d.source << ':'
                << d.line.value_or(UINT64_MAX) << ':' << d.code << ':' << d.message;
        return out.str();
    };
    if (diagnostics(a) != diagnostics(b))
        throw std::runtime_error("window pruning changed capacity/marker diagnostics");
    for (const auto* order : {"Old_2.4", "Random"}) {
        for (const auto* primary : {"OneBestScore", "AllBestScore"}) {
            SelectionConfig config{range, 10000, 10, order, primary};
            LegacyRandomState left{std::mt19937(311), {}}, right = left;
            const auto expected = selectedSnapshot(read, a, config, left);
            const auto actual = selectedSnapshot(read, b, config, right);
            if (expected != actual ||
                left.engine != right.engine)
                throw std::runtime_error(std::string("window pruning changed selection or random consumption ") +
                    order + "/" + primary + "\nexpected=" + expected + "\nactual=" + actual);
        }
    }
}
}

int main() {
    try {
        if (std::holds_alternative<Failure>(krinon_stitch::match_run::initialize())) return 1;
        checkSingletonBounds();
        checkMultiSeedBounds();
        std::mt19937 random(271111);
        std::string text(3000, 'A');
        for (auto& base : text) base = "ACGT"[random() % 4];
        text.replace(120, 2, "GT"); text.replace(178, 2, "AG");
        text.replace(700, 300, std::string(300, 'A'));
        text.replace(1020, 2, "GT"); text.replace(1098, 2, "AG");
        text.replace(1120, 2, "CT"); text.replace(1198, 2, "AC");
        // A short tail cannot reach the GT/AG split eight bases to its left;
        // the same seed pair becomes stitchable after a preceding exon merge.
        text.replace(1610, 40, std::string(40, 'A'));
        text.replace(1620, 4, "AGGT");
        text.replace(1690, 30, std::string(30, 'A'));
        text.replace(1688, 2, "CC");
        text.replace(1690, 10, text.substr(1620, 10));
        // Disjoint paired loci: a weak pair initially covers the best single
        // mate at the first locus, then loses the final paired score range.
        text.replace(2000, 300, std::string(300, 'T'));
        text.replace(2000, 20, std::string(20, 'A'));
        text.replace(2040, 10, std::string(10, 'C'));
        text.replace(2100, 20, std::string(20, 'A'));
        text.replace(2140, 20, std::string(20, 'C'));
        auto bases = std::make_shared<std::vector<BaseCode>>(4096, BaseCode::GenomePadding);
        for (unsigned i = 0; i < text.size(); ++i) (*bases)[i] = static_cast<BaseCode>(std::string_view("ACGT").find(text[i]));
        auto storage = std::make_shared<GenomeStorage>();
        storage->metadata = {{{ChromosomeId{0}, "chr", GenomeOffset{0}, text.size()}}, GenomeOffset{4096}, "dp-test"};
        storage->sequence_storage = bases; storage->forward = *bases;
        std::vector<SjdbEntry> junctions{{{0}, {{120}, {180}}, {{120}, {180}}, Strand::Plus, Motif::GT_AG, 0, 0, {104}, {180}}};
        junctions.push_back({{1}, {{1400}, {1450}}, {{1400}, {1450}}, Strand::Plus, Motif::Noncanonical, 2, 3, {1384}, {1450}});
        auto reference = std::make_shared<GenomeReferenceData>(storage, junctions, std::vector<BaseCode>{}, 16);
        const auto view = reference->view();
        const auto star_single = checked(makeStarSingleStitcher(reference));
#ifdef KRINON_DP_DIRECT
        const auto krinon_single = checked(makeKrinonCompactDirectSingleStitcher(reference));
#elif defined(KRINON_DP_COMPACT)
        const auto krinon_single = checked(makeKrinonCompactSingleStitcher(reference));
#else
        const auto krinon_single = checked(makeKrinonSingleStitcher(reference));
#endif
        const auto compact_single = checked(makeKrinonCompactDirectSingleStitcher(reference));
        const auto star_pair = checked(makeStarPairedStitcher(reference));
        const auto krinon_pair = checked(makeKrinonPairedStitcher(reference));
        StitchCommonConfig common{};
        common.alignIntronMin = 21; common.alignSJoverhangMin = 5; common.alignSJDBoverhangMin = 3;
        common.alignSJstitchMismatchNmax = {0, -1, 0, 0};
        common.alignTranscriptsPerReadNmax = 10000; common.alignEndsType = "Local";
        common.alignSoftClipAtReferenceEnds = true; common.outFilterIntronMotifs = "None";
        common.outFilterIntronStrands = "RemoveInconsistentStrands"; common.outSAMstrandField = "None";
        common.outFilterMismatchNoverLmax = 0.3; common.outFilterMultimapScoreRange = 1;
        common.alignSplicedMateMapLminOverLmate = 0.66;
        const ScoreConfig score{0, -8, -4, -8, -2, -2, -2, -2, 1, 2, -0.25};
        const auto explicit_exception_facts=checkDomainCacheBypass(*reference, text, common, score);
        const CompatibilityLimits limits{650, 1024, 20, 10000, 255};
        std::uint64_t cases = 0, legacy_differences = 0;
        struct Example { std::string sequence; std::vector<WindowSeed> seeds; };
        std::vector<Example> examples;
        examples.push_back({text.substr(100, 60), {seed(0,100,12),seed(8,108,16),seed(22,122,10),seed(35,135,12),seed(48,148,12)}});
        examples.push_back({text.substr(100,20)+text.substr(180,30), {seed(0,100,12),seed(8,108,12),seed(20,180,12),seed(28,188,12),seed(40,200,10)}});
        examples.push_back({text.substr(400,20)+text.substr(425,30), {seed(0,400,12),seed(8,408,12),seed(20,425,12),seed(30,435,20)}});
        examples.push_back({text.substr(400,20)+"AAC"+text.substr(420,30), {seed(0,400,12),seed(8,408,12),seed(23,420,12),seed(35,432,18)}});
        examples.push_back({text.substr(600,20)+text.substr(650,3)+text.substr(680,20), {seed(0,600,12),seed(8,608,12),seed(20,650,3),seed(23,680,12),seed(31,688,12)}});
        examples.push_back({std::string(60,'A'), {seed(0,720,20),seed(10,730,20),seed(25,745,20),seed(40,760,20),seed(0,750,20),seed(30,780,30)}});
        examples.push_back({std::string(10,'A')+text.substr(0,40), {seed(10,0,15),seed(25,15,20)}});
        examples.push_back({text.substr(2980,20)+std::string(20,'A'), {seed(0,2980,10),seed(10,2990,10)}});
        examples.push_back({text.substr(400,20)+text.substr(415,30), {seed(0,400,20),seed(20,415,15),seed(35,430,15)}});
        examples.push_back({text.substr(1000,20)+text.substr(1100,20)+text.substr(1200,20),
            {seed(0,1000,20),seed(20,1100,20),seed(40,1200,20)}});
        examples.push_back({text.substr(1380,20)+text.substr(1450,30), {seed(0,1380,20),seed(20,1450,30)}});
        for (auto& piece : examples.back().seeds) piece.sjdb = JunctionId{1};
        // Shared starts and ends retain distinct edge/path scoring metadata.
        // The last two sources have the same end but different annotation IDs.
        examples.push_back({text.substr(100,20)+text.substr(180,30),
            {seed(0,100,12),seed(0,100,20),seed(8,108,12),seed(10,110,10),seed(20,180,12),seed(32,192,18)}});
        examples.back().seeds[2].repeat_count = 2;
        examples.back().seeds[2].anchor = false;
        examples.back().seeds[3].sjdb = JunctionId{0};
        // Fixed explicit revived-domain paths plus reproducible overlap/tie sets.
        examples.push_back({text.substr(1610,20)+text.substr(1700,20),{seed(0,1610,5),seed(5,1615,10),seed(15,1625,5),seed(20,1700,20)}});
        // Additional deterministic prefixed/revived-tail contexts. This full
        // traversal increases real reuse but does not hit cached budget rejection;
        // the exact cumulative check is covered by the narrow production sequence
        // above using the established domain-cache fixture, not a random search.
        Example prefixed{text.substr(1595,10)+text.substr(1610,20)+text.substr(1700,20),
            {seed(0,1595,5),seed(10,1610,5),seed(15,1615,10),seed(25,1625,5),seed(30,1700,20)}};
        prefixed.sequence[7]='N';prefixed.sequence[29]='N';examples.push_back(std::move(prefixed));
        std::mt19937 compact_random(2501);
        for(unsigned fixture=0;fixture<8;++fixture){Example x{text.substr(400,90),{}};for(unsigned k=0;k<5;++k){const auto start=compact_random()%61;x.seeds.push_back(seed(start,400+start,20));}x.seeds.push_back(x.seeds[fixture%5]);examples.push_back(std::move(x));}
        std::array<std::uint64_t,4> compact_facts{};
#ifndef NDEBUG
        std::array<std::uint64_t,4> direct_exception_facts=explicit_exception_facts;
#endif
        for (unsigned mode = 0; mode < 8; ++mode) {
            common.outFilterIntronMotifs = mode % 3 == 0 ? "None" :
                mode % 3 == 1 ? "RemoveNoncanonical" : "RemoveNoncanonicalUnannotated";
            common.outFilterIntronStrands = mode & 1 ? "None" : "RemoveInconsistentStrands";
            common.outSAMstrandField = mode & 2 ? "intronMotif" : "None";
            common.alignTranscriptsPerWindowNmax = mode % 3 + 1;
            common.insertion_flush_right = mode & 1;
            common.alignSoftClipAtReferenceEnds = !(mode & 2);
            SingleStitchConfig single{common, {bool(mode & 4), bool(mode & 4)}};
            PairedStitchConfig paired{common, {{{bool(mode & 4), false}, {false, bool(mode & 4)}}}, mode & 2 ? 40ULL : 0ULL, 0, false};
            auto sw = checked(star_single->createWorkspace(single, score, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(single, score, view, limits, {}));
            auto cw = checked(compact_single->createWorkspace(single,score,view,limits,{}));
            auto sp = checked(star_pair->createWorkspace(paired, score, view, limits, {}));
            auto kp = checked(krinon_pair->createWorkspace(paired, score, view, limits, {}));
            for (unsigned example = 0; example < examples.size(); ++example) {
                auto data = examples[example];
                if (mode & 2) data.sequence[data.sequence.size()/2] = 'N';
                if (mode & 1) data.sequence[15] = data.sequence[15] == 'A' ? 'C' : 'A';
                std::stable_sort(data.seeds.begin(), data.seeds.end(), [](const auto& a, const auto& b) { return a.read_start.value < b.read_start.value; });
                auto prepared = prepareSingleFastq("@single", mode & 4 ? reverseComplement(data.sequence) : data.sequence, std::string(data.sequence.size(),'I'), cases);
                auto raw = prepared.mapping.view(); raw.budget.mismatch_limit = mode % 4;
                auto input = SingleMappingRead::fromPrepared(std::move(raw));
                for (unsigned mask = 1; mask < (1u << data.seeds.size()); ++mask) {
                    AlignmentWindow window{}; window.alive = true;
                    window.orientation = mode & 4 ? Orientation::Reverse : Orientation::Forward;
                    for (unsigned i = 0; i < data.seeds.size(); ++i) if (mask & (1u << i)) window.seeds.push_back(data.seeds[i]);
                    if (mask & 1) window.last_anchor = window.seeds.size() - 1;
                    if (example == 1 && mode % 2 == 0) for (auto& s : window.seeds) s.sjdb = JunctionId{0};
                    WindowBatch windows{view.generation, {window}, {}};
                    CandidateSet a,b;
                    checked(star_single->stitchSingle(input, windows, view, single, score, *sw, a));
                    checked(krinon_single->stitchSingle(input, windows, view, single, score, *kw, b));
                    CandidateSet compact;
                    checked(compact_single->stitchSingle(input,windows,view,single,score,*cw,compact));
                    if(krinon_stitch::compactDirectBorrowedForOracle(*cw)!=std::optional<std::size_t>{0})throw std::runtime_error("direct descriptors survive successful read return");
                    auto baseline_mates=krinon_stitch::mateScoresForOracle(*kw);if(!baseline_mates)baseline_mates=krinon_stitch::compactMateScoresForOracle(*kw);if(!baseline_mates)baseline_mates=krinon_stitch::compactDirectMateScoresForOracle(*kw);
                    if(!baseline_mates||snapshot(compact)!=snapshot(b)||krinon_stitch::compactDirectMateScoresForOracle(*cw)!=baseline_mates)throw std::runtime_error("compact/legacy full candidates or mate scores mode="+std::to_string(mode)+" example="+std::to_string(example)+" mask="+std::to_string(mask));
                    checkBound(*reference, input.view(), window, score, a);
                    checkBound(*reference, input.view(), window, score, b);
                    verifyTransitions(*reference, input.view(), window,
                        {single.common, score, {single.force_end_extension, {false, false}}});
                    if (mask + 1 == (1u << data.seeds.size()))
                        verifyTailDomains(*reference, input.view(), window,
                            {single.common, score, {single.force_end_extension, {false, false}}});
                    CandidateSet oracle;
                    checked(krinon_stitch::exhaustiveReference(input.view(), windows, view, *reference,
                        {single.common, score, {single.force_end_extension, {false, false}}}, oracle));
                    legacy_differences += snapshot(a) != snapshot(b);
                    a = std::move(oracle);
                    if (snapshot(a) != snapshot(b)) throw std::runtime_error("SE mode="+std::to_string(mode)+" example="+std::to_string(example)+" mask="+std::to_string(mask)+"\n"+snapshot(a)+"\n"+snapshot(b));
                    ++cases;
                }
            }
            if(const auto facts=krinon_stitch::compactDirectReuseFactsForOracle(*cw))for(unsigned k=0;k<4;++k)compact_facts[k]+=(*facts)[k];
#ifndef NDEBUG
            if(const auto facts=krinon_stitch::compactDirectExceptionFactsForOracle(*cw))for(unsigned k=0;k<4;++k)direct_exception_facts[k]+=(*facts)[k];
#endif
            for (unsigned trial = 0; trial < 128; ++trial) {
                const auto second_start = trial % 3 == 0 ? 140 : trial % 3 == 1 ? 260 : 95;
                auto first = text.substr(100, 60);
                auto second = reverseComplement(text.substr(second_start, 60));
                if (trial & 64) { first = reverseComplement(text.substr(second_start,60)); second = text.substr(100,60); }
                if (trial & 1) first[30] = 'N';
                auto prepared = preparePairedFastq("@pair/1",first,std::string(60,'I'),"@pair/2",second,std::string(60,'I'),cases);
                auto raw = prepared.mapping.view(); raw.budget.mismatch_limit = mode % 4;
                auto input = PairedMappingRead::fromPrepared(std::move(raw));
                AlignmentWindow window{}; window.alive = true;
                std::array<WindowSeed,6> seeds{seed(5,105,15),seed(20,120,20),seed(40,140,15),
                    seed(66,second_start+5,15,1),seed(81,second_start+20,20,1),seed(101,second_start+40,15,1)};
                if (trial & 64) {
                    window.orientation = Orientation::Reverse;
                    for (auto& s : seeds) s.mate = s.mate == MateId::First ? MateId::Second : MateId::First;
                }
                for (unsigned i = 0; i < seeds.size(); ++i) if (trial & (1u << i)) window.seeds.push_back(seeds[i]);
                if (window.seeds.empty()) continue;
                if (trial & 64) window.last_anchor = window.seeds.size() - 1;
                WindowBatch windows{view.generation,{window},{}};
                CandidateSet a,b;
                checked(star_pair->stitchPair(input,windows,view,paired,score,*sp,a));
                checked(krinon_pair->stitchPair(input,windows,view,paired,score,*kp,b));
                checkBound(*reference, input.view(), window, score, a);
                checkBound(*reference, input.view(), window, score, b);
                verifyTransitions(*reference, input.view(), window,
                    {paired.common, score, paired.force_end_extension, paired.alignMatesGapMax, paired.protrusion_bases_max});
                CandidateSet oracle;
                checked(krinon_stitch::exhaustiveReference(input.view(), windows, view, *reference,
                    {paired.common, score, paired.force_end_extension, paired.alignMatesGapMax, paired.protrusion_bases_max}, oracle));
                legacy_differences += snapshot(a) != snapshot(b);
                a = std::move(oracle);
                if (snapshot(a)!=snapshot(b)) throw std::runtime_error("PE mode="+std::to_string(mode)+" trial="+std::to_string(trial)+"\n"+snapshot(a)+"\n"+snapshot(b));
                ++cases;
            }
        }
        // Two predecessor seeds describe the same segment. Different arrivals
        // must still deliver candidates in DFS order after cell-wise evaluation,
        // including when the last compulsory anchor is inside the seed list.
        for (const auto capacity : {1u, 3u}) {
            auto options = common;
            options.alignTranscriptsPerWindowNmax = capacity;
            options.alignSoftClipAtReferenceEnds = true;
            SingleStitchConfig config{options, {false, false}};
            auto sw = checked(star_single->createWorkspace(config, score, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
            auto input = prepareSingleFastq("@converging", text.substr(400, 60), std::string(60, 'I'), 0);
            for (const auto anchor : {-1, 0, 2, 4}) {
                for (const auto repeated : {false, true}) {
                    AlignmentWindow window{};
                    window.alive = true;
                    window.seeds = {seed(0,400,10), seed(12,412,10), seed(12,412,10),
                                    seed(24,424,12), seed(36,436,14)};
                    for (auto& piece : window.seeds) {
                        piece.anchor = false;
                        piece.repeat_count = repeated ? 2 : 1;
                    }
                    if (anchor >= 0) window.last_anchor = anchor;
                    WindowBatch windows{view.generation, {window}, {}};
                    CandidateSet a,b;
                    checked(star_single->stitchSingle(input.mapping, windows, view, config, score, *sw, a));
                    checked(krinon_single->stitchSingle(input.mapping, windows, view, config, score, *kw, b));
                    CandidateSet oracle;
                    checked(krinon_stitch::exhaustiveReference(input.mapping.view(), windows, view, *reference,
                        {config.common, score, {config.force_end_extension, {false, false}}}, oracle));
                    legacy_differences += snapshot(a) != snapshot(b);
                    a = std::move(oracle);
                    if (snapshot(a) != snapshot(b))
                        throw std::runtime_error("cell-order convergence/anchor candidate order differs");
                    compareSelection(input.mapping.view(), a, b, options.outFilterMultimapScoreRange);
                    ++cases;
                }
            }
        }
        // Multiple windows exercise the global threshold and both pieces of
        // cross-window state: candidate capacity and per-mate best scores.
        auto scores = score;
        scores.scoreGenomicLengthLog2scale = 0;
        common.alignTranscriptsPerWindowNmax = 3;
        common.alignTranscriptsPerReadNmax = 10000;
        common.alignSoftClipAtReferenceEnds = true;
        const auto make_window = [](unsigned id, std::vector<WindowSeed> seeds) {
            AlignmentWindow window{};
            window.id = WindowId{id}; window.alive = true; window.seeds = std::move(seeds);
            return window;
        };
        auto single_read = prepareSingleFastq("@windows", text.substr(100, 60), std::string(60, 'I'), 0);
        const auto strong = make_window(0, {seed(0, 100, 60)});
        const auto weak = make_window(1, {seed(30, 2999, 1)});
        auto last = strong; last.id = WindowId{2};
        const auto weak_bound = krinon_stitch::windowScoreBound(*reference, single_read.mapping.view(), weak, 2);
        auto spliced_read = prepareSingleFastq("@reward", text.substr(100,20) + text.substr(180,30), std::string(50,'I'), 0);
        auto junction_window = make_window(0, {seed(0,100,20), seed(20,180,30)});
        for (auto& piece : junction_window.seeds) piece.sjdb = JunctionId{0};
        for (const auto reward : {0, 2, 12}) {
            auto scoring = scores; scoring.sjdbScore = reward;
            SingleStitchConfig config{common, {false, false}};
            auto workspace = checked(star_single->createWorkspace(config, scoring, view, limits, {}));
            CandidateSet candidates;
            checked(star_single->stitchSingle(spliced_read.mapping, {view.generation,{junction_window},{}},
                view, config, scoring, *workspace, candidates));
            checkBound(*reference, spliced_read.mapping.view(), junction_window, scoring, candidates);
            if (!candidates.best || candidates.candidates[candidates.best->value].metrics.score != 50 + reward)
                throw std::runtime_error("annotated-junction reward fixture did not exercise positive scoring");
            ++cases;
        }
        for (unsigned mode = 0; mode < 6; ++mode) {
            auto options = common;
            auto scoring = scores;
            options.outFilterMultimapScoreRange = mode == 1 ? 60 - weak_bound.maximum : 1;
            if (mode == 2) { options.alignTranscriptsPerWindowNmax = 1; options.alignTranscriptsPerReadNmax = 3; }
            if (mode == 3) scoring.scoreGap = 1;
            if (mode == 4) scoring.scoreGenomicLengthLog2scale = 0.25;
            SingleStitchConfig config{options, {false, false}};
            auto sw = checked(star_single->createWorkspace(config, scoring, view, limits, {}));
            auto kw = checked(krinon_single->createWorkspace(config, scoring, view, limits, {}));
            WindowBatch windows{view.generation, {strong, weak, last}, {}};
            if (mode == 5) std::swap(windows.windows[0], windows.windows[1]);
            CandidateSet a,b;
            checked(star_single->stitchSingle(single_read.mapping, windows, view, config, scoring, *sw, a));
            checked(krinon_single->stitchSingle(single_read.mapping, windows, view, config, scoring, *kw, b));
            compareSelection(single_read.mapping.view(), a, b, options.outFilterMultimapScoreRange);
            if (mode == 0) {
                if (b.windows.size() != 2 || a.windows.size() != 3)
                    throw std::runtime_error("low-scoring single window was not pruned");
            } else if (snapshot(a) != snapshot(b))
                throw std::runtime_error("threshold/capacity/configuration exception changed candidates");
            ++cases;
        }
        // Exercise the dynamic SE capacity proof against an unpruned oracle.
        // These windows each have one candidate, below the configured maximum.
        {
            struct Capture {
                std::optional<std::string> previous;
                std::ostringstream output;
                std::streambuf* buffer;
                Capture() {
                    if (const auto* value = std::getenv("KRINON_STITCH_GRAPH_STATS")) previous = value;
                    setenv("KRINON_STITCH_GRAPH_STATS", "1", 1);
                    buffer = std::cerr.rdbuf(output.rdbuf());
                }
                ~Capture() {
                    std::cerr.rdbuf(buffer);
                    if (previous) setenv("KRINON_STITCH_GRAPH_STATS", previous->c_str(), 1);
                    else unsetenv("KRINON_STITCH_GRAPH_STATS");
                }
                std::uint64_t count(const std::string& name) const {
                    const auto log = output.str();
                    const auto start = log.find(" " + name + "=");
                    if (start == std::string::npos) throw std::runtime_error("missing pruning diagnostic: " + name);
                    return std::stoull(log.substr(start + name.size() + 2));
                }
            };
            auto options = common;
            options.alignTranscriptsPerWindowNmax = 3;
            options.alignTranscriptsPerReadNmax = 10;
            auto dead = weak; dead.alive = false;
            auto empty = weak; empty.seeds.clear();
            const auto check = [&](std::vector<AlignmentWindow> list, StitchCommonConfig config,
                                   ScoreConfig scoring, std::array<unsigned,4> expected) {
                for (unsigned i = 0; i < list.size(); ++i) list[i].id = WindowId{i};
                WindowBatch batch{view.generation, std::move(list), {}};
                SingleStitchConfig single_config{config, {false, false}};
                CandidateSet actual, oracle;
                checked(krinon_stitch::exhaustiveReference(single_read.mapping.view(), batch, view,
                    *reference, {config, scoring}, oracle));
#if defined(KRINON_DP_COMPACT) || defined(KRINON_DP_DIRECT)
                // Test the real compact bound policy before enabling legacy-only observation.
                auto compact_workspace = checked(krinon_single->createWorkspace(single_config, scoring, view, limits, {}));
                checked(krinon_single->stitchSingle(single_read.mapping, batch, view, single_config, scoring,
                    *compact_workspace, actual));
                compareSelection(single_read.mapping.view(), oracle, actual, config.outFilterMultimapScoreRange);
                compact_workspace.reset();
                actual = {};
#endif
                Capture capture;
#if defined(KRINON_DP_DIRECT)
                const auto observed = checked(makeKrinonCompactDirectSingleStitcher(reference));
#elif defined(KRINON_DP_COMPACT)
                const auto observed = checked(makeKrinonCompactSingleStitcher(reference));
#else
                const auto& observed = krinon_single;
#endif
                if (observed->backendId() != "krinon-single-stitch-v1")
                    throw std::runtime_error("graph observation did not bind the legacy stitcher");
                auto workspace = checked(observed->createWorkspace(single_config, scoring, view, limits, {}));
                checked(observed->stitchSingle(single_read.mapping, batch, view, single_config, scoring,
                    *workspace, actual));
                workspace.reset(); // Emit the cumulative diagnostic counters.
                compareSelection(single_read.mapping.view(), oracle, actual, config.outFilterMultimapScoreRange);
                const std::array<std::string,4> fields{
                    "windows", "se_bound_evaluated", "se_bound_skipped", "se_bound_capacity_blocked"};
                for (unsigned i = 0; i < fields.size(); ++i)
                    if (capture.count(fields[i]) != expected[i])
                        throw std::runtime_error("unexpected " + fields[i] + ": " + capture.output.str());
                ++cases;
            };
            check({dead, strong, empty, weak, dead, last}, options, scores, {2,2,1,0});
            check({strong, weak, weak, last}, options, scores, {3,2,1,1});
            check({weak, strong, weak, last}, options, scores, {3,2,1,1});
            auto equal_score = options;
            equal_score.outFilterMultimapScoreRange = 60 - weak_bound.maximum;
            check({strong, weak, weak, last}, equal_score, scores, {4,2,0,1});
            auto capacity = options;
            capacity.alignTranscriptsPerWindowNmax = 1;
            capacity.alignTranscriptsPerReadNmax = 3;
            check({strong, weak, last}, capacity, scores, {2,0,0,1});
            capacity.alignTranscriptsPerReadNmax = 4;
            check({strong, weak, last}, capacity, scores, {2,2,1,0});
            capacity.alignTranscriptsPerReadNmax = 1;
            check({strong, weak, last}, capacity, scores, {0,0,0,0});
            auto positive = scores; positive.scoreGap = 1;
            check({strong, weak, weak, last}, options, positive, {4,0,0,0});
            positive = scores; positive.scoreGenomicLengthLog2scale = .25;
            check({strong, weak, weak, last}, options, positive, {4,0,0,0});
            check({dead, empty}, options, scores, {0,0,0,0});

            // Reuse each workspace across changing window counts and thresholds.
            // Include tight capacities, score ties, both orientations and windows
            // rejected by finish(), so actual occupancy differs from the bound.
            std::mt19937 pruning_random(71203);
            auto rejected = make_window(0, {seed(0, 100, 1)});
            auto reverse = weak; reverse.orientation = Orientation::Reverse;
            const std::array<AlignmentWindow,7> choices{strong, weak, last, dead, empty, rejected, reverse};
            for (unsigned w : {1u, 3u, 100u}) for (unsigned p : {3u, 10u, 401u}) {
                auto config = options;
                config.alignTranscriptsPerWindowNmax = w;
                config.alignTranscriptsPerReadNmax = p;
                SingleStitchConfig single_config{config, {false, false}};
                auto workspace = checked(krinon_single->createWorkspace(single_config, scores, view, limits, {}));
                for (unsigned repeat = 0; repeat < 60; ++repeat) {
                    WindowBatch batch{view.generation, {}, {}};
                    const unsigned count = repeat % 15;
                    for (unsigned i = 0; i < count; ++i) {
                        batch.windows.push_back(choices[pruning_random() % choices.size()]);
                        batch.windows.back().id = WindowId{i};
                    }
                    CandidateSet actual, oracle;
                    checked(krinon_single->stitchSingle(single_read.mapping, batch, view, single_config, scores,
                        *workspace, actual));
                    checked(krinon_stitch::exhaustiveReference(single_read.mapping.view(), batch, view,
                        *reference, {config, scores}, oracle));
                    compareSelection(single_read.mapping.view(), oracle, actual, config.outFilterMultimapScoreRange);
                    ++cases;
                }
            }
        }
        auto paired_read = preparePairedFastq("@windows/1", text.substr(100,60), std::string(60,'I'),
            "@windows/2", reverseComplement(text.substr(260,60)), std::string(60,'I'), 0);
        const auto pair = make_window(0, {seed(0,100,60), seed(61,260,60,1)});
        const auto second_weak = make_window(2, {seed(91,2999,1,1)});
        for (unsigned mode = 0; mode < 2; ++mode) {
            PairedStitchConfig config{common, {}, 0, 0, false};
            auto sw = checked(star_pair->createWorkspace(config, scores, view, limits, {}));
            auto kw = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
            WindowBatch windows{view.generation, {mode == 0 ? pair : strong, weak, second_weak}, {}};
            CandidateSet a,b;
            checked(star_pair->stitchPair(paired_read.mapping, windows, view, config, scores, *sw, a));
            checked(krinon_pair->stitchPair(paired_read.mapping, windows, view, config, scores, *kw, b));
            compareSelection(paired_read.mapping.view(), a, b, common.outFilterMultimapScoreRange);
            if (a.windows.size() != 3 || b.windows.size() != (mode == 0 ? 1 : 2))
                throw std::runtime_error("paired score pruning lost the per-mate update");
            ++cases;
        }
        {
            using namespace krinon_stitch;
            StitchGraph graph;
            auto w = make_window(0, {seed(0,100,10),seed(0,100,20),seed(10,110,10)});
            const auto a = graph.seed(initialPath(w,0));
            const auto b = graph.seed(initialPath(w,1));
            const auto c = graph.seed(initialPath(w,2));
            if (graph.exons[a].from != graph.exons[b].from || graph.exons[b].to != graph.exons[c].to ||
                graph.exons[a].to == graph.exons[c].from)
                throw std::runtime_error("coordinate nodes did not merge within their bipartite class");
            w = make_window(0, {seed(2048,1ULL<<60,10),seed(2048,1ULL<<60,10),seed(2049,1ULL<<60,10)});
            const auto x = graph.seed(initialPath(w,0));
            const auto y = graph.seed(initialPath(w,1));
            const auto z = graph.seed(initialPath(w,2));
            if (graph.exons[x].from != graph.exons[y].from || graph.exons[x].from == graph.exons[z].from ||
                graph.exons[x].from == graph.exons[a].from)
                throw std::runtime_error("large-coordinate node fallback aliases different coordinates");
            ++cases;
        }
        {
            auto options = common;
            options.alignTranscriptsPerWindowNmax = 10;
            PairedStitchConfig config{options, {}, 50, 0, false};
            auto workspace = checked(krinon_pair->createWorkspace(config, scores, view, limits, {}));
            auto input = preparePairedFastq("@mate-retention/1", std::string(20,'A'), std::string(20,'I'),
                "@mate-retention/2", std::string(20,'G'), std::string(20,'I'), 0);
            auto window = make_window(0, {seed(0,2000,20),seed(0,2100,20),
                seed(21,2040,10,1),seed(21,2140,20,1)});
            WindowBatch windows{view.generation,{window},{}};
            CandidateSet actual, expected;
            checked(krinon_pair->stitchPair(input.mapping, windows, view, config, scores, *workspace, actual));
            checked(krinon_stitch::exhaustiveReference(input.mapping.view(), windows, view, *reference,
                {config.common,scores,config.force_end_extension,config.alignMatesGapMax,0}, expected));
            if (snapshot(actual) != snapshot(expected))
                throw std::runtime_error("single mate lost when its paired dominator leaves the score range\n" +
                    snapshot(actual) + "\n" + snapshot(expected));
            if (expected.candidates.size() != 2 || !expected.candidates[1].single_mate ||
                expected.candidates[1].genome_start.value != 2000)
                throw std::runtime_error("single-mate retention fixture did not exercise recovery");
            ++cases;
        }
        {
            using namespace krinon_stitch;
            const auto input = prepareSingleFastq("@revived-edge", text.substr(1610,20)+text.substr(1700,20), std::string(40,'I'), 0);
            const auto window = make_window(0, {seed(0,1610,15), seed(15,1625,5), seed(20,1700,20)});
            Settings settings{common, score};
            HistoryPool histories;
            ExtensionCache extensions;
            TransitionCache transitions;
            histories.reset(); extensions.reset(); transitions.reset();
            TransitionEngine engine(*reference, input.mapping.view(), window, settings, histories, extensions, transitions);
            PathState result, merged;
            const auto pair = geometry(window.seeds[1], window.seeds[2]);
            if (engine.join(initialPath(window,1), 2, pair, result))
                throw std::runtime_error("short-tail fixture unexpectedly stitched");
            if (!engine.join(initialPath(window,0), 1, geometry(window.seeds[0],window.seeds[1]), merged) ||
                !engine.join(merged, 2, pair, result) || result.blocks != 2 || result.counts.mismatches != 0)
                throw std::runtime_error("context-dependent edge was permanently discarded");
            verifyTransitions(*reference, input.mapping.view(), window, settings);
            SingleStitchConfig config{common, {false,false}};
            auto workspace = checked(krinon_single->createWorkspace(config, score, view, limits, {}));
            CandidateSet graph, oracle;
            const WindowBatch windows{view.generation,{window},{}};
            checked(krinon_single->stitchSingle(input.mapping, windows, view, config, score, *workspace, graph));
            checked(exhaustiveReference(input.mapping.view(), windows, view, *reference, settings, oracle));
            if (snapshot(graph) != snapshot(oracle)) throw std::runtime_error("revived edge changed the exact result");
            ++cases;
        }
        // A dense collinear graph has millions of seed subsets but many
        // equivalent states. Its exact output is a single perfect alignment.
        {
            auto options = common;
            options.alignTranscriptsPerWindowNmax = 100;
            options.alignSoftClipAtReferenceEnds = true;
            SingleStitchConfig config{options, {false, false}};
            auto input = prepareSingleFastq("@dense", text.substr(400,48), std::string(48,'I'), 0);
            auto dense = make_window(0, {});
            for (unsigned i = 0; i < 24; ++i) dense.seeds.push_back(seed(2*i, 400+2*i, 2));
            WindowBatch windows{view.generation, {dense}, {}};
            auto workspace = checked(krinon_single->createWorkspace(config, scores, view, limits, {}));
            CandidateSet actual;
            checked(krinon_single->stitchSingle(input.mapping, windows, view, config, scores, *workspace, actual));
            if (actual.candidates.size() != 1 || actual.candidates[0].metrics.score != 48 ||
                actual.candidates[0].metrics.matches != 48 || actual.candidates[0].blocks.size() != 1 ||
                actual.candidates[0].blocks[0].genome_start.value != 400 || actual.candidates[0].blocks[0].length != 48)
                throw std::runtime_error("dense exact graph lost the perfect merged exon");
            ++cases;
            // Reuse immutable kernels/reference across 32 independent workspaces.
            // A smaller graph keeps this concurrency check focused on isolation.
            windows.windows[0].seeds.resize(6);
            checked(krinon_single->stitchSingle(input.mapping, windows, view, config, scores, *workspace, actual));
            const auto expected = snapshot(actual);
            std::array<std::string,32> outputs;
            std::vector<std::thread> threads;
            for (unsigned i = 0; i < outputs.size(); ++i) threads.emplace_back([&, i] {
                try {
                    auto local = checked(krinon_single->createWorkspace(config, scores, view, limits, {}));
                    CandidateSet candidate;
                    for (unsigned reuse = 0; reuse < 4; ++reuse) {
                        checked(krinon_single->stitchSingle(input.mapping, windows, view, config, scores, *local, candidate));
                        if (snapshot(candidate) != expected) throw std::runtime_error("workspace reuse/thread mismatch");
                    }
                    outputs[i] = snapshot(candidate);
                } catch (const std::exception& e) { outputs[i] = e.what(); }
            });
            for (auto& thread : threads) thread.join();
            for (const auto& result : outputs) if (result != expected) throw std::runtime_error(result);
            cases += outputs.size();
        }
        // Same finite logical n, capacity error and following-read recovery.
        {
            auto legacy=checked(makeKrinonSingleStitcher(reference));
            SingleStitchConfig config{common,{false,false}};
            const auto failText=[](const Failure& f){return std::to_string(int(f.kind))+":"+std::to_string(int(f.stage))+":"+std::to_string(f.legacy_exit_code)+":"+f.message;};
            for(auto budget:std::array<std::uint64_t,4>{1,krinon_stitch::legacySingleWorkspaceBytes(1024)-1,krinon_stitch::legacySingleWorkspaceBytes(1024),krinon_stitch::legacySingleWorkspaceBytes(2048)-1}){
                auto x=legacy->createWorkspace(config,score,view,limits,{budget,128}),y=compact_single->createWorkspace(config,score,view,limits,{budget,128});
                if(x.index()!=y.index())throw std::runtime_error("compact changed finite-budget admission");
                if(const auto* failure=std::get_if<Failure>(&x)){if(failText(*failure)!=failText(std::get<Failure>(y)))throw std::runtime_error("compact workspace failure differs");continue;}
                auto& a=std::get<std::unique_ptr<StageWorkspace>>(x);auto& b=std::get<std::unique_ptr<StageWorkspace>>(y);auto read=prepareSingleFastq("@capacity-reuse",text.substr(400,60),std::string(60,'I'),0);
                WindowBatch batch{view.generation,{make_window(0,{})},{}};batch.windows[0].seeds.assign(1025,seed(0,400,20));CandidateSet ca,cb;
                auto sa=legacy->stitchSingle(read.mapping,batch,view,config,score,*a,ca),sb=compact_single->stitchSingle(read.mapping,batch,view,config,score,*b,cb);
                if(krinon_stitch::compactDirectBorrowedForOracle(*b)!=std::optional<std::size_t>{0})throw std::runtime_error("direct descriptors survive capacity Failure return");
                if(!std::holds_alternative<Failure>(sa)||!std::holds_alternative<Failure>(sb)||failText(std::get<Failure>(sa))!=failText(std::get<Failure>(sb))||snapshot(ca)!=snapshot(cb))throw std::runtime_error("compact read capacity failure semantics");
                batch.windows[0].seeds={seed(0,400,20),seed(20,420,20),seed(40,440,20)};
                checked(legacy->stitchSingle(read.mapping,batch,view,config,score,*a,ca));checked(compact_single->stitchSingle(read.mapping,batch,view,config,score,*b,cb));
                if(snapshot(ca)!=snapshot(cb))throw std::runtime_error("compact failed workspace reuse differs");compareSelection(read.mapping.view(),ca,cb,common.outFilterMultimapScoreRange);
                for(unsigned count:{0u,1u,2u,3u,0u,3u}){
                    batch.windows[0].seeds.clear();for(unsigned i=0;i<count;++i)batch.windows[0].seeds.push_back(seed(i*20,400+i*20,20));
                    checked(legacy->stitchSingle(read.mapping,batch,view,config,score,*a,ca));checked(compact_single->stitchSingle(read.mapping,batch,view,config,score,*b,cb));
                    if(krinon_stitch::compactDirectBorrowedForOracle(*b)!=std::optional<std::size_t>{0})throw std::runtime_error("direct descriptors survive empty/small/large read return");
                    if(snapshot(ca)!=snapshot(cb))throw std::runtime_error("direct adjacent empty/small/large window epoch reuse");
                }
            }
        }
#ifndef NDEBUG
        std::cout<<"direct exception branches fresh="<<direct_exception_facts[0]<<" cached="<<direct_exception_facts[1]<<" cached_budget_reject="<<direct_exception_facts[2]<<" fresh_reject="<<direct_exception_facts[3]<<'\n';
        if(std::any_of(direct_exception_facts.begin(),direct_exception_facts.end(),[](auto n){return !n;}))throw std::runtime_error("direct exception fixture must cover each production branch");
#endif
        std::cout<<"compact actual reuse normal="<<compact_facts[0]<<" initial_same_end="<<compact_facts[1]<<" exception_hits="<<compact_facts[2]<<" exception_requests="<<compact_facts[3]<<'\n';
        if(!compact_facts[0]||!compact_facts[1]||!compact_facts[2])throw std::runtime_error("compact fixture must exercise all actual cache-reuse branches");
        std::cout << cases << " exhaustive and multi-window comparisons agree; score bounds verified; "
                  << legacy_differences << " legacy snapshots changed under the batch/high-score retention policy\n";
    return 0; // Also defined when the complete oracle is included under a renamed main.
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
