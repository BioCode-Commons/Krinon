#include "../../pipeline/paired_end/overlap.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../reference/genome.hpp"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

using namespace krinon::star2711b;
namespace {
template<class T> T checked(Result<T> result) {
    if (auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
    return std::get<T>(std::move(result));
}

struct Workspace final : StageWorkspace {
    WorkspaceIdentity id{};
    const WorkspaceIdentity& identity() const noexcept override { return id; }
    void reset() noexcept override {}
};

struct Mapper final : ISingleCandidateMapper {
    CandidateSet source{};
    std::string_view backendId() const noexcept override { return "test-merged"; }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget&) const override {
        return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>());
    }
    Status mapSingle(const SingleMappingRead&, StageWorkspace&, CandidateSet& out) const override {
        out = source;
        return std::monostate{};
    }
    void add(AlignmentCandidate candidate) {
        candidate.id = CandidateId{source.candidates.size()};
        source.windows.front().ordered.push_back(candidate.id);
        source.candidates.push_back(std::move(candidate));
    }
};

std::string reverseComplement(std::string bases) {
    std::reverse(bases.begin(), bases.end());
    for (auto& b : bases)
        b = b == 'A' ? 'T' : b == 'T' ? 'A' : b == 'C' ? 'G' : b == 'G' ? 'C' : 'N';
    return bases;
}

constexpr ScoreConfig score{-2, -5, -3, -4, -7, -3, -6, -2, 0, 5, -0.5};

// Score both mates independently using the final projection. Count both observations at shared
// positions and derive every score from the aligned bases.
void verify(const AlignmentCandidate& c, const MappingRead& pair,
            std::span<const BaseCode> genome, Score boundary_score) {
    const auto& bases = pair.encoded[c.original_read_orientation == Orientation::Forward ? 0 : 2];
    std::uint64_t matches = 0, mismatches = 0, length = 0;
    for (const auto& block : c.blocks) {
        length += block.length;
        for (std::size_t i = 0; i < block.length; ++i) {
            const auto a = bases.at(block.read_start.value + i);
            const auto b = genome[block.genome_start.value + i];
            if (a > BaseCode::T || b > BaseCode::T) continue;
            if (a == b) ++matches;
            else ++mismatches;
        }
    }
    const auto span = c.blocks.back().genome_start.value + c.blocks.back().length -
                      c.blocks.front().genome_start.value;
    const auto penalty = Score(std::ceil(std::log2(double(span)) * score.scoreGenomicLengthLog2scale - 0.5));
    if (length != c.read_length || length != c.metrics.mapped_length ||
        matches != c.metrics.matches || mismatches != c.metrics.mismatches ||
        c.metrics.score != Score(matches) - Score(mismatches) + boundary_score + penalty ||
        c.boundaries.size() + 1 != c.blocks.size())
        throw std::runtime_error("merged score differs from independent mate scores");
}
} // namespace

int main() {
    std::mt19937 rng(709);
    std::string text;
    for (unsigned i = 0; i < 140; ++i) text += "ACGT"[rng() % 4];
    auto bases = std::make_shared<std::vector<BaseCode>>(1024);
    for (auto& b : *bases) b = BaseCode(rng() % 4);
    for (std::size_t i = 0; i < text.size(); ++i)
        (*bases)[i] = BaseCode(std::string_view("ACGT").find(text[i]));
    for (const auto p : {1, 23, 45, 56, 63, 79, 215, 239, 291}) (*bases)[p] = BaseCode::N;
    auto storage = std::make_shared<GenomeStorage>();
    storage->metadata = {{{ChromosomeId{0}, "chr", GenomeOffset{0}, bases->size()}},
                         GenomeOffset{1024}, "merged-test"};
    storage->sequence_storage = bases;
    storage->forward = *bases;
    auto reference = std::make_shared<GenomeReferenceData>(storage, std::vector<SjdbEntry>{},
                                                          std::vector<BaseCode>{}, 0);
    auto refiner = checked(makeStarPairedOverlapRefiner(reference));
    for (unsigned shared : {15u, 16u, 17u, 32u, 47u, 53u}) {
        const bool contained = shared == 53;
        const auto offset = contained ? 6u : 64u - shared;
        const auto length = 64u + 53u - shared;
        auto a = text.substr(0, 64), b = text.substr(offset, 53);
        if (shared >= 32) {
            a[offset + 2] = 'N';
            b[8] = 'N';
            a[offset + 15] = b[15] = 'N';
            b[16] = b[16] == 'A' ? 'C' : 'A';
        }
        for (bool swap : {false, true}) for (bool reverse : {false, true}) {
            const auto& first = swap ? b : a;
            const auto second = reverseComplement(swap ? a : b);
            auto pair = preparePairedFastq("@test/1", first, std::string(first.size(), 'I'),
                "@test/2", second, std::string(second.size(), 'I'), 0);
            const auto strand = reverse ? Orientation::Reverse : Orientation::Forward;
            const auto start = reverse ? length - offset - shared : offset;
            Mapper mapper;
            mapper.source.windows.push_back({WindowId{0}, {}});
            mapper.add({}); // Zero covered bases.
            AlignmentCandidate full{};
            full.orientation = full.original_read_orientation = strand;
            full.metrics.matches = full.metrics.score = length;
            full.blocks.push_back({{0}, {0}, length, MateId::First, {}});
            mapper.add(full);
            mapper.add(full); // Equal scores retain the original order.
            auto clip = full;
            clip.blocks.front().length = 4;
            mapper.add(clip); // Leading mate only.
            const bool complex = shared >= 32;
            if (complex) {
                // All four boundaries are strictly within the shared interval.
                auto split = full;
                split.blocks.clear();
                std::uint64_t g = 180;
                auto block = [&](unsigned pos, unsigned size, unsigned gap) {
                    g += gap;
                    split.blocks.push_back({{pos}, {g}, size, MateId::First, {}});
                    g += size;
                };
                block(0, start + 3, 0);
                block(start + 5, 5, 0);
                block(start + 10, 4, 3);
                block(start + 14, 4, 24);
                block(start + 18, length - start - 18, 27);
                split.boundaries = {{BoundaryKind::Insertion, {}, 0, {}, 0, 0},
                                    {BoundaryKind::Deletion, {}, 0, {}, 0, 0},
                                    {BoundaryKind::Intron, Motif::GC_AG, 0, {}, 0, 0},
                                    {BoundaryKind::Intron, Motif::Noncanonical, 1, {}, 0, 0}};
                mapper.add(std::move(split));
            }
            for (unsigned cap : {0u, 1u, 2u, 9u, 10u}) {
                const OverlapConfig config{shared, 0.2};
                auto work = checked(refiner->createWorkspace(config, mapper, {650, 1024, cap, 100, 255}, {}));
                CandidateSet result{};
                result.markers.legacy_map_marker = 123;
                result.best = CandidateId{0};
                result.candidates.emplace_back().metrics.score = 999;
                OverlapState state{};
                checked(refiner->refinePair(pair.mapping, reference->view(), config, score, mapper,
                                            *work, result, state));
                const auto count = (cap >= 1) + 2 * (cap >= 2) + (complex && cap >= 10);
                if (!state.replaced || state.accepted || state.overlapping_bases != shared ||
                    state.mate_starts_in_merged[swap ? 0 : 1] != offset ||
                    result.markers.legacy_map_marker != 123 || result.candidates.size() != std::size_t(count) ||
                    result.best.has_value() != bool(count))
                    throw std::runtime_error("overlap geometry, cap or replacement changed");
                for (const auto& candidate : result.candidates) {
                    const bool split = candidate.blocks.size() == 10;
                    const auto boundary = score.scoreInsOpen + 2 * score.scoreInsBase +
                        score.scoreDelOpen + 3 * score.scoreDelBase + score.scoreGap +
                        score.scoreGapGCAG + score.sjdbScore;
                    verify(candidate, pair.mapping.view(), reference->starGenome(), split ? 2 * boundary : 0);
                }
                if (cap >= 2) {
                    const auto& c = result.candidates.front();
                    if (c.blocks.size() != 2 || c.read_length != 117 ||
                        c.boundaries[0].kind != BoundaryKind::MateGap ||
                        c.blocks[0].mate != (reverse ? MateId::Second : MateId::First) ||
                        result.windows.front().ordered[1].value != 1)
                        throw std::runtime_error("merged projection changed mate or tie order");
                }
            }
        }
    }

    // Cover the first complete 64-start vector, its tail, and groups
    // straddling offsets 64 and 128 in either physical mate.
    for (unsigned start : {0u, 1u, 6u, 63u, 64u, 65u, 127u, 128u, 129u}) {
        for (unsigned common : {10u, 71u, 101u}) {
            auto a = std::string(start + common, 'A');
            auto b = std::string(common + 11, 'A');
            for (auto& c : a) c = "ACGT"[rng() % 4];
            for (auto& c : b) c = "ACGT"[rng() % 4];
            b.replace(0, common, a, start, common);
            if (common == 101) b[start % 8] = 'N';
            for (bool swap : {false, true}) {
                const auto& first = swap ? b : a;
                const auto second = reverseComplement(swap ? a : b);
                auto pair = preparePairedFastq("@mask/1", first, std::string(first.size(), 'I'),
                    "@mask/2", second, std::string(second.size(), 'I'), 0);
                Mapper mapper;
                const OverlapConfig config{10, 0.01};
                auto work = checked(refiner->createWorkspace(config, mapper, {650, 1024, 20, 100, 255}, {}));
                CandidateSet result{};
                OverlapState state{};
                checked(refiner->refinePair(pair.mapping, reference->view(), config, score, mapper,
                                            *work, result, state));
                if (state.overlapping_bases != common || state.mate_starts_in_merged[swap ? 0 : 1] != start ||
                    state.replaced)
                    throw std::runtime_error("wrong overlap after rejecting impossible starts");
            }
        }
    }
}
