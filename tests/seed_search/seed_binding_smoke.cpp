#include "../../runtime/reference_service.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../seed_search/sa_delivery.hpp"
#include "../../seed_search/sa_delivery_native.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <filesystem>
#include <exception>
#include <iostream>
#include <random>
#include <sstream>
#include <thread>
#include <stdexcept>

using namespace krinon::star2711b;

namespace {
template<class T> T checked(Result<T> result) {
    if (std::holds_alternative<Failure>(result))
        throw std::runtime_error(std::get<Failure>(result).message);
    return std::get<T>(std::move(result));
}
void checked(Status result) {
    if (std::holds_alternative<Failure>(result))
        throw std::runtime_error(std::get<Failure>(result).message);
}
std::string snapshot(const StarSeedSearchResult& result) {
    std::ostringstream out;
    const auto& c = result.counters;
    out << result.map_marker << ':' << c.all_alignments << ':' << c.unique_alignments
        << ':' << c.multiple_alignments << ':' << c.min_multimaps << ':' << c.min_multimap_length
        << ':' << c.max_unique_length << ':' << c.no_good_piece_length;
    for (const auto& split : result.splits)
        out << '|' << split.read.begin.value << ',' << split.read.end.value << ',' << int(split.mate);
    for (const auto& p : result.pieces)
        out << ';' << p.read_start << ',' << p.length << ',' << p.direction << ',' << p.multiplicity
            << ',' << p.sa_begin << ',' << p.sa_end << ',' << p.fragment;
    return out.str();
}

class FixedPieceSearch final : public ISuffixSeedSearch {
public:
    explicit FixedPieceSearch(std::vector<SuffixSeedPiece> pieces) : pieces_(std::move(pieces)) {}
    Status search(const MappingRead&, SuffixSeedSearchResult& out) const override {
        out.pieces = pieces_;
        out.splits.clear();
        out.map_marker = 0;
        return std::monostate{};
    }
private:
    std::vector<SuffixSeedPiece> pieces_;
};

void checkFixedDelivery(const std::shared_ptr<const GenomeReferenceData>& reference,
    const std::shared_ptr<const SuffixArrayIndex>& original_index,
    const std::shared_ptr<const SeedSearchPlan>& plan) {
    const auto real = reference->storage().forward.size();
    const auto synthetic = reference->synthetic().size();
    const auto overhang = reference->sjdbOverhang();
    constexpr std::uint64_t length = 8;
    if (real < length || overhang < length || synthetic < 2 * overhang + 1)
        throw std::runtime_error("fixed delivery fixture requires real and junction sequences");
    const auto forward_synthetic = 2 * real + 40;
    const auto reverse_synthetic = forward_synthetic + synthetic + 20;
    // The initial interval emits no blocks: donor-only, ending exactly at the
    // split, and acceptor-only. No position is in a 20-byte physical guard.
    std::vector<std::uint64_t> positions{
        forward_synthetic, forward_synthetic + overhang - length, forward_synthetic + overhang,
        0, real - length, real + 20, 2 * real + 20 - length,
    };
    for (std::size_t junction = 0; junction < reference->junctions().size(); ++junction) {
        const auto base = junction * (2 * overhang + 1);
        for (const auto within : {std::uint64_t{0}, overhang - length, overhang - length + 1,
            overhang - 1, overhang, 2 * overhang - length}) {
            const auto offset = base + within;
            positions.push_back(forward_synthetic + offset);
            positions.push_back(reverse_synthetic + synthetic - (offset + length));
        }
        // Identical ranks deliberately preserve repeated donor/acceptor pairs.
        positions.push_back(forward_synthetic + base + overhang - 1);
        positions.push_back(positions.back());
    }
    // Physical endpoints of both synthetic regions, still outside the guards.
    positions.push_back(forward_synthetic + synthetic - length);
    positions.push_back(reverse_synthetic);
    const std::array<std::pair<std::uint64_t, std::uint64_t>, 4> regions{{
        {0, real}, {real + 20, 2 * real + 20},
        {forward_synthetic, forward_synthetic + synthetic}, {reverse_synthetic, reverse_synthetic + synthetic},
    }};
    std::array<bool, 4> seen_regions{};
    for (const auto position : positions) {
        bool valid = false;
        for (unsigned region = 0; region < regions.size(); ++region) {
            if (position >= regions[region].first && position + length <= regions[region].second) {
                seen_regions[region] = valid = true;
                break;
            }
        }
        if (!valid) throw std::runtime_error("fixed delivery position touches a physical guard");
    }
    if (!std::all_of(seen_regions.begin(), seen_regions.end(), [](bool seen) { return seen; }))
        throw std::runtime_error("fixed delivery fixture missed a physical region");
    std::vector<SuffixSeedPiece> pieces;
    for (std::uint64_t direction = 0; direction < 2; ++direction) {
        for (std::uint64_t mate = 0; mate < 2; ++mate) {
            const auto read_start = mate ? 23 : 3;
            pieces.push_back({std::uint64_t(read_start), length, direction, positions.size(),
                0, positions.size() - 1, mate});
            pieces.push_back({std::uint64_t(read_start), length, direction, 3, 0, 2, mate});
            // Start the packed reader at a nonzero/non-byte-aligned rank too.
            pieces.push_back({std::uint64_t(read_start), length, direction, positions.size() - 1,
                1, positions.size() - 1, mate});
        }
    }
    const auto block_text = [](const SeedHitBlock& block, Orientation orientation) {
        std::ostringstream out;
        out << block.read_start.value << ',' << block.genome_start.value << ',' << block.length << ','
            << unsigned(block.mate) << ',' << (block.junction ? block.junction->value : UINT64_MAX) << ','
            << unsigned(orientation);
        return out.str();
    };
    std::array<std::vector<std::vector<std::string>>, 2> generic_results;
    for (const bool packed33 : {false, true}) {
        auto suffixes = packed33 ? PackedSuffixArray::zeroed(positions.size(), 33) :
            PackedSuffixArray(positions, original_index->physicalLength());
        if (packed33)
            for (std::size_t rank = 0; rank < positions.size(); ++rank) suffixes.set(rank, positions[rank]);
        if ((suffixes.bitWidth() == 33) != packed33)
            throw std::runtime_error("fixed delivery fixture did not select both packed-reader paths");
        auto index = std::make_shared<SuffixArrayIndex>(original_index->identity(), reference,
            std::filesystem::path{}, "fixed-delivery-test", 0, 0, original_index->physicalLength(),
            std::move(suffixes), std::vector<PrefixRange>{}, StarPrefixIndex{}, false);
        auto finder = makeSuffixSeedFinder(index, reference, plan,
            std::make_unique<FixedPieceSearch>(pieces), "fixed-delivery-test");
        auto workspace = checked(finder->createWorkspace({}, {}));
        for (unsigned revert = 0; revert < 2; ++revert) {
            MappingRead read{};
            read.fragment = {0, 99};
            read.budget = {0, 41, 40, 40};
            read.revert_strand = revert;
            read.mates = {{20, 20, {}, {{0}, {20}}, false}, {20, 20, {}, {{21}, {41}}, true}};
            SeedBatch batch;
            checked(finder->find(read, *workspace, batch));
            SuffixSeedNativeView native_view;
            if (!batch.occurrences->borrowNativeView(native_view)) throw std::runtime_error("missing native borrow");
            bool saw_empty = false, saw_junction = false;
            for (const auto& seed : batch.seeds) {
                std::vector<std::string> cursor_blocks, visitor_blocks, direct_blocks;
                std::vector<std::pair<SeedHitBlock, Orientation>> cursor_values;
                std::optional<std::pair<std::uint64_t, std::uint64_t>> junction_starts;
                auto cursor = checked(batch.occurrences->open(seed.occurrences));
                std::uint64_t ordinal = 0;
                SeedHitPage page{};
                do {
                    checked(cursor->next(2, page));
                    for (const auto& hit : page.hits) {
                        if (hit.visit_ordinal != ordinal++) throw std::runtime_error("fixed cursor ordinal changed");
                        for (const auto& block : hit.blocks) {
                            cursor_blocks.push_back(block_text(block, hit.orientation));
                            cursor_values.emplace_back(block, hit.orientation);
                        }
                        if (hit.blocks.size() == 2 && !junction_starts)
                            junction_starts = std::pair{hit.blocks[0].genome_start.value, hit.blocks[1].genome_start.value};
                    }
                } while (!page.end);
                checked(batch.occurrences->visit(seed.occurrences, [&](const SeedHitView& hit) {
                    for (const auto& block : hit.blocks) visitor_blocks.push_back(block_text(block, hit.orientation));
                    if (hit.blocks.size() == 2) {
                        saw_junction = true;
                        const auto& donor = hit.blocks[0];
                        const auto& acceptor = hit.blocks[1];
                        if (!donor.junction || !acceptor.junction || donor.junction->value != acceptor.junction->value)
                            throw std::runtime_error("fixed junction lost its paired annotation");
                        const auto& junction = reference->junctions()[donor.junction->value];
                        if (donor.genome_start.value + donor.length != junction.donor_sequence_begin.value + overhang ||
                            acceptor.genome_start.value != junction.acceptor_sequence_begin.value ||
                            acceptor.read_start.value != donor.read_start.value + donor.length ||
                            donor.length + acceptor.length != length)
                            throw std::runtime_error("fixed junction donor/acceptor order changed");
                    }
                    return true;
                }));
                checked(batch.occurrences->visitBlocks(seed.occurrences,
                    [&](const SeedHitBlock& block, Orientation orientation) {
                        direct_blocks.push_back(block_text(block, orientation)); return true;
                    }));
                if (direct_blocks != cursor_blocks || direct_blocks != visitor_blocks)
                    throw std::runtime_error("fixed ordered block delivery differs from cursor/visitor");
                saw_empty |= direct_blocks.empty();
                // Every possible stop includes stopping after just the donor.
                // For empty intervals, even an always-false callback is unused.
                for (std::size_t stop = 1; stop <= cursor_blocks.size() + 1; ++stop) {
                    std::vector<std::string> prefix;
                    checked(batch.occurrences->visitBlocks(seed.occurrences,
                        [&](const SeedHitBlock& block, Orientation orientation) {
                            prefix.push_back(block_text(block, orientation)); return prefix.size() < stop;
                        }));
                    std::vector<std::string> native_prefix;
                    checked(native_view.visitBlocks(seed.occurrences,
                        [&](const SeedHitBlock& block, Orientation orientation) {
                            native_prefix.push_back(block_text(block, orientation)); return native_prefix.size() < stop;
                        }));
                    if (native_prefix != prefix) throw std::runtime_error("native walker cancellation differs");
                    const auto count = std::min(stop, cursor_blocks.size());
                    if (prefix != std::vector<std::string>(cursor_blocks.begin(), cursor_blocks.begin() + count))
                        throw std::runtime_error("fixed delivery cancellation changed an ordered prefix");
                }
                if (!packed33) generic_results[revert].push_back(direct_blocks);
                else if (direct_blocks != generic_results[revert][seed.occurrences.set.value])
                    throw std::runtime_error("33-bit and generic delivery differ on identical ranks");
                // Filter the independent cursor stream, retaining order and
                // duplicates. Both packed readers use these same selections.
                for (unsigned mode = 0; mode < 10; ++mode) {
                    std::array<std::vector<std::uint16_t>, 2> labels;
                    for (auto& bins : labels) bins.assign(real + 1, mode == 0 ? 0 : UINT16_MAX);
                    SeedBlockSelection selection{{labels[0], labels[1]}, 0, UINT16_MAX};
                    if (mode == 2) {
                        selection.bin_shift = 2;
                        for (unsigned strand = 0; strand < 2; ++strand)
                            for (std::size_t i = 0; i < labels[strand].size(); ++i)
                                if ((i + strand) % 3 == 0) labels[strand][i] = 0;
                    }
                    if (mode == 3) selection.labels[0] = {}; // Empty metadata delivers conservatively.
                    if (mode == 4) for (auto& bins : selection.labels) bins = bins.first(1); // OOB bins deliver.
                    if (mode == 5 || mode == 6) selection.bin_shift = mode == 5 ? 64 : 65;
                    if (mode == 7) {
                        selection.excluded_label = 42;
                        for (auto& bins : labels) for (std::size_t i = 0; i < bins.size(); ++i)
                            bins[i] = i % 2 ? 42 : 7;
                    }
                    if (mode >= 8 && junction_starts) {
                        const auto selected_start = mode == 8 ? junction_starts->first : junction_starts->second;
                        for (auto& bins : labels) bins.at(selected_start) = 0;
                        if (junction_starts->first == junction_starts->second)
                            throw std::runtime_error("junction-side selection fixture has identical starts");
                    }
                    std::vector<std::string> expected;
                    for (const auto& [block, orientation] : cursor_values) {
                        const auto strand = static_cast<unsigned>(orientation);
                        bool include = true;
                        if (strand < 2 && selection.bin_shift < 64 && !selection.labels[strand].empty()) {
                            const auto bin = block.genome_start.value / (std::uint64_t{1} << selection.bin_shift);
                            if (bin < selection.labels[strand].size())
                                include = selection.labels[strand][bin] != selection.excluded_label;
                        }
                        if (include) expected.push_back(block_text(block, orientation));
                    }
                    for (std::size_t stop = 1; stop <= expected.size() + 1; ++stop) {
                        std::vector<std::string> actual;
                        checked(batch.occurrences->visitSelectedBlocks(seed.occurrences, selection,
                            [&](const SeedHitBlock& block, Orientation orientation) {
                                actual.push_back(block_text(block, orientation)); return actual.size() < stop;
                            }));
                        std::vector<std::string> native_actual, bitmap_actual;
                        checked(native_view.visitSelectedBlocks(seed.occurrences, selection,
                            [&](const SeedHitBlock& block, Orientation orientation) {
                                native_actual.push_back(block_text(block, orientation)); return native_actual.size() < stop;
                            }));
                        std::array<std::vector<std::uint64_t>, 2> bits;
                        for (unsigned strand = 0; strand < 2; ++strand) {
                            const auto bins = selection.labels[strand];
                            bits[strand].resize(bins.size() / 64 + (bins.size() % 64 != 0));
                            for (std::size_t bin = 0; bin < bins.size(); ++bin)
                                if (bins[bin] != selection.excluded_label)
                                    bits[strand][bin/64] |= std::uint64_t{1} << (bin%64);
                        }
                        const NativeSeedBlockSelection bitmap{selection, {bits[0], bits[1]}};
                        checked(native_view.visitSelectedBlocks(seed.occurrences, bitmap,
                            [&](const SeedHitBlock& block, Orientation orientation) {
                                bitmap_actual.push_back(block_text(block, orientation)); return bitmap_actual.size() < stop;
                            }));
                        std::vector<std::string> prepared_actual;
                        const PreparedNativeSeedBlockSelection prepared(bitmap);
                        checked(native_view.visitSelectedBlocks(seed.occurrences, prepared,
                            [&](const SeedHitBlock& block, Orientation orientation) {
                                prepared_actual.push_back(block_text(block, orientation)); return prepared_actual.size() < stop;
                            }));
                        if (native_actual != actual || bitmap_actual != actual || prepared_actual != actual)
                            throw std::runtime_error("native selected/bitmap ordered prefix differs");
                        const auto count = std::min(stop, expected.size());
                        if (actual != std::vector<std::string>(expected.begin(), expected.begin() + count))
                            throw std::runtime_error("selected delivery changed a filtered cursor prefix");
                    }
                }
            }
            if (!saw_empty || !saw_junction) throw std::runtime_error("fixed delivery coverage was incomplete");
        }
    }
}
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const auto directory = std::filesystem::temp_directory_path() /
        ("krinon-seed-smoke-" + std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count()));
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() { std::error_code error; std::filesystem::remove_all(path, error); }
    } cleanup{directory};
    try {
        GenomeReferenceService references;
        auto ready = checked(references.buildBase(ReferenceBuildRequest{
            {std::filesystem::path(argv[1])}, directory,
            BackendOptions{"krinon-reference-v1", 1,
                {OptionProvenance{"genomeChrBinNbits", {}, {"8"}, "test"}}}}));
        AnnotationConfig annotation{};
        annotation.sjdbGTFfile = std::filesystem::path(argv[2]);
        annotation.sjdbGTFfeatureExon = "exon";
        annotation.sjdbGTFtagExonParentTranscript = "transcript_id";
        annotation.sjdbGTFtagExonParentGene = "gene_id";
        annotation.sjdbOverhang = 16;
        annotation.limitSjdbInsertNsj = 100;
        ready = checked(references.applyAnnotations(
            ready.lease, ReferenceAnnotationRequest{annotation, directory}));
        auto reference = std::dynamic_pointer_cast<const GenomeReferenceData>(ready.lease);
        SuffixArrayIndexBackend backend;
        SearchIndexRequest request{"krinon-sa", directory/"index.sa",
            BackendOptions{"krinon-sa-v3", 3,
                {OptionProvenance{"genomeSAindexNbases", {}, {"4"}, "test"}}}};
        auto index = std::dynamic_pointer_cast<const SuffixArrayIndex>(
            checked(backend.build(request, reference)));
        if (!index || reference->junctions().empty())
            throw std::runtime_error("test index is incomplete");
        MappingRead read{};
        read.fragment = FragmentId{0, 17};
        read.encoded[0].assign(reference->synthetic().begin()+8,
                               reference->synthetic().begin()+24);
        read.encoded[1].reserve(read.encoded[0].size());
        for (auto base : read.encoded[0]) {
            const auto code = static_cast<std::uint8_t>(base);
            read.encoded[1].push_back(code < 4 ?
                static_cast<BaseCode>(code^3) : base);
        }
        read.encoded[2].assign(read.encoded[1].rbegin(), read.encoded[1].rend());
        read.mates.push_back(PreparedMate{16, 16, {},
            ReadRange{ReadOffset{0}, ReadOffset{16}}, false});
        read.budget = ReadBudget{0, 16, 16, 16};

        const SeedConfig config{50, 0, 1.0, 10000, 1000, 12, 5, 10, 0};
        StarSeedSearch native(index, reference, config);
        const auto native_result = checked(native.search(read));
        SeedDeliveryContract delivery{SeedContract::Star2711bEquivalent,
            HitOrder::Star2711b, true, true, true, 1,
            std::string(star_seed_search_domain)};
        auto plan = std::make_shared<SeedSearchPlan>(SeedSearchPlan{
            delivery, std::nullopt, config, BackendOptions{}});
        checkFixedDelivery(reference, index, plan);
        StarSeedAlgorithmFactory factory;
        auto finder = checked(factory.bind(index, reference, plan));
        auto workspace = checked(finder->createWorkspace({}, WorkspaceBudget{}));
        SeedBatch batch{};
        checked(finder->find(read, *workspace, batch));
        if (batch.seeds.size() != native_result.pieces.size() ||
            batch.splits.size() != native_result.splits.size() ||
            batch.markers.legacy_map_marker != native_result.map_marker ||
            !batch.occurrences)
            throw std::runtime_error("public seed output differs from native search");
        bool crossing_junction = false;
        for (std::size_t i = 0; i < batch.seeds.size(); ++i) {
            const auto& seed = batch.seeds[i];
            const auto& piece = native_result.pieces[i];
            if (seed.read.begin.value != piece.read_start ||
                seed.read.end.value != piece.read_start+piece.length ||
                seed.multiplicity.value != piece.multiplicity ||
                seed.multiplicity.precision != CountPrecision::Exact)
                throw std::runtime_error("public seed fields differ from STAR PC");
            auto cursor = checked(batch.occurrences->open(seed.occurrences));
            std::uint64_t count = 0;
            SeedHitPage page{};
            do {
                checked(cursor->next(3, page));
                for (const auto& hit : page.hits) {
                    if (hit.visit_ordinal != count++)
                        throw std::runtime_error("seed hit order changed");
                    if (hit.blocks.size() == 2 &&
                        hit.blocks[0].junction && hit.blocks[1].junction)
                        crossing_junction = true;
                }
            } while (!page.end);
            // STAR counts every matching SA suffix in multiplicity, but its
            // junction projection discards synthetic hits that do not cross
            // the donor/acceptor boundary.
            if (count > piece.multiplicity)
                throw std::runtime_error("seed cursor invented occurrences");
            std::uint64_t visited = 0;
            checked(batch.occurrences->visit(seed.occurrences,
                [&](const SeedHitView& hit) {
                    if (hit.visit_ordinal != visited++)
                        throw std::runtime_error("seed visitor order changed");
                    return true;
                }));
            if (visited != count)
                throw std::runtime_error("seed cursor and visitor disagree");
            visited=0;
            checked(batch.occurrences->visitBatch(seed.occurrences,
                [&](std::span<const SeedHitView> hits) {
                    for (const auto& hit : hits)
                        if (hit.visit_ordinal!=visited++)
                            throw std::runtime_error("batched seed order changed");
                    return true;
                }));
            if (visited!=count) throw std::runtime_error("batched seed count differs");
            unsigned calls=0;
            checked(batch.occurrences->visitBatch(seed.occurrences,
                [&](std::span<const SeedHitView> hits) {
                    if (hits.empty() || calls++) throw std::runtime_error("batch early stop ignored");
                    return false;
                }));
            if (calls!=unsigned(count!=0)) throw std::runtime_error("batch early stop lost hits");
        }
        // The light anchor pass must match full projection, including donor/
        // acceptor order and stopping between the two sides of a junction.
        for (const auto& seed : batch.seeds) {
            std::vector<std::pair<std::uint64_t, unsigned>> full, anchors;
            checked(batch.occurrences->visit(seed.occurrences, [&](const SeedHitView& hit) {
                for (const auto& b : hit.blocks)
                    full.emplace_back(b.genome_start.value, unsigned(hit.orientation));
                return true;
            }));
            std::vector<std::string> complete_blocks, direct_blocks;
            const auto block_text = [](const SeedHitBlock& block, Orientation orientation) {
                std::ostringstream out;
                out << block.read_start.value << ',' << block.genome_start.value << ','
                    << block.length << ',' << unsigned(block.mate) << ','
                    << (block.junction ? block.junction->value : UINT64_MAX) << ','
                    << unsigned(orientation);
                return out.str();
            };
            checked(batch.occurrences->visit(seed.occurrences, [&](const SeedHitView& hit) {
                for (const auto& block : hit.blocks) complete_blocks.push_back(block_text(block, hit.orientation));
                return true;
            }));
            checked(batch.occurrences->visitBlocks(seed.occurrences,
                [&](const SeedHitBlock& block, Orientation orientation) {
                    direct_blocks.push_back(block_text(block, orientation)); return true;
                }));
            if (direct_blocks != complete_blocks) throw std::runtime_error("direct block projection differs");
            unsigned direct_calls = 0;
            checked(batch.occurrences->visitBlocks(seed.occurrences,
                [&](const SeedHitBlock&, Orientation) { ++direct_calls; return false; }));
            if (direct_calls != unsigned(!complete_blocks.empty()))
                throw std::runtime_error("direct block early stop differs");
            checked(batch.occurrences->visitAnchors(seed.occurrences,
                [&](GenomeOffset start, Orientation direction) {
                    anchors.emplace_back(start.value, unsigned(direction)); return true;
                }));
            if (anchors != full) throw std::runtime_error("anchor projection changed order/coordinates");
            for (std::size_t stop = 1; stop <= full.size(); ++stop) {
                anchors.clear();
                checked(batch.occurrences->visitAnchors(seed.occurrences,
                    [&](GenomeOffset start, Orientation direction) {
                        anchors.emplace_back(start.value, unsigned(direction));
                        return anchors.size() < stop;
                    }));
                if (anchors != decltype(full)(full.begin(), full.begin()+stop))
                    throw std::runtime_error("anchor early stop changed");
            }
        }
        // Normal mapping reclaims exclusive storage without creating a lease
        // control block. Retaining/cursor paths below must still be immutable.
        const auto* exclusive = batch.occurrences.get();
        for (unsigned iteration = 0; iteration < 3; ++iteration) {
            checked(finder->find(read, *workspace, batch));
            if (batch.occurrences.get() != exclusive)
                throw std::runtime_error("exclusive seed source was not reused");
        }
        // A retained source or cursor must not be recycled by the next find().
        auto retained = batch;
        const auto retained_id = retained.occurrences->identity().source;
        auto cursor = checked(retained.occurrences->open(retained.seeds.front().occurrences));
        for (unsigned iteration = 0; iteration < 3; ++iteration) {
            checked(finder->find(read, *workspace, batch));
            if (batch.occurrences->identity().source.value == retained_id.value ||
                retained.occurrences->identity().source.value != retained_id.value)
                throw std::runtime_error("retained seed source was mutated");
        }
        SeedHitPage retained_page{};
        checked(cursor->next(10000, retained_page));
        if (retained_page.hits.empty()) throw std::runtime_error("retained cursor lost hits");
        if (!crossing_junction)
            throw std::runtime_error("junction-spanning occurrence was not projected");
        {
            const auto* published = batch.occurrences.get();
            std::array<std::jthread, 8> observers;
            std::array<bool, 8> stable{};
            for (unsigned i = 0; i < observers.size(); ++i)
                observers[i] = std::jthread([&, i] {
                    std::shared_ptr<const ISeedOccurrenceSource> held = batch.occurrences;
                    stable[i] = held.get() == published;
                });
            for (auto& observer : observers) observer.join();
            if (!std::all_of(stable.begin(), stable.end(), [](bool value) { return value; }))
                throw std::runtime_error("concurrent lease promotion changed source identity");
        }
        // Recycled storage must not revive an old weak lease (or mutate an
        // observer which locks it concurrently). Releasing the last published
        // owner ends that control block, even while its storage is cached.
        std::weak_ptr<const ISeedOccurrenceSource> old_weak = batch.occurrences;
        batch.occurrences.reset();
        if (!old_weak.expired()) throw std::runtime_error("unpublished source kept a weak lease alive");
        checked(finder->find(read, *workspace, batch));
        if (!old_weak.expired()) throw std::runtime_error("source reuse revived a weak lease");
        // Occurrence ownership must survive workspace destruction. Concurrent
        // workers must never generate aliasing source handles, even across ID
        // allocation blocks and repeated searches for the same fragment.
        workspace.reset();
        {
            SuffixSeedNativeView held;
            if (!retained.occurrences->borrowNativeView(held)) throw std::runtime_error("retained native source lost borrow");
            std::vector<std::uint64_t> old_blocks, native_blocks;
            const auto handle = retained.seeds.front().occurrences;
            checked(retained.occurrences->visitBlocks(handle, [&](const SeedHitBlock& b, Orientation) {
                old_blocks.push_back(b.genome_start.value); return true;
            }));
            checked(held.visitBlocks(handle, [&](const SeedHitBlock& b, Orientation) {
                native_blocks.push_back(b.genome_start.value); return true;
            }));
            if (old_blocks.empty() || old_blocks != native_blocks) throw std::runtime_error("retained native view changed after workspace destruction");
            auto independent = checked(retained.occurrences->open(handle));
            retained.occurrences.reset(); // Held is deliberately never used again.
            SeedHitPage page;
            checked(independent->next(10000, page));
            if (page.hits.empty()) throw std::runtime_error("cursor snapshot depended on native borrow");
        }
        checked(batch.occurrences->visit(batch.seeds.front().occurrences,
            [](const SeedHitView&) { return true; }));
        std::array<std::vector<std::uint64_t>, 8> ids;
        std::array<std::exception_ptr, 8> errors{};
        std::vector<std::jthread> workers;
        for (std::size_t worker = 0; worker < ids.size(); ++worker)
            workers.emplace_back([&, worker] {
                try {
                    auto scratch = checked(finder->createWorkspace({}, {}));
                    for (unsigned n = 0; n < 4200; ++n) {
                        SeedBatch current;
                        checked(finder->find(read, *scratch, current));
                        ids[worker].push_back(current.occurrences->identity().source.value);
                    }
                } catch (...) { errors[worker] = std::current_exception(); }
            });
        for (auto& worker : workers) worker.join();
        std::vector<std::uint64_t> all_ids;
        for (std::size_t worker = 0; worker < ids.size(); ++worker) {
            if (errors[worker]) std::rethrow_exception(errors[worker]);
            all_ids.insert(all_ids.end(), ids[worker].begin(), ids[worker].end());
        }
        std::sort(all_ids.begin(), all_ids.end());
        if (std::adjacent_find(all_ids.begin(), all_ids.end()) != all_ids.end())
            throw std::runtime_error("concurrent seed source identities collided");
        // A sparse 14-base directory must return exactly the same ordered PC
        // and counters as the independently bounded dense 4-base search.
        request.artifact = directory/"index14.sa";
        request.options.values[0].resolved_tokens = {"14"};
        auto wide_index = std::dynamic_pointer_cast<const SuffixArrayIndex>(
            checked(backend.build(request, reference)));
        StarSeedSearch sparse(wide_index, reference, config);
        std::mt19937 random(991);
        const auto& forward = reference->storage().forward;
        for (unsigned trial = 0; trial < 500; ++trial) {
            const auto length = 5+trial%60;
            const auto start = random()%(forward.size()-length);
            read.encoded[0].assign(forward.begin()+start, forward.begin()+start+length);
            if (trial%3 == 0)
                for (auto& b : read.encoded[0]) b = BaseCode(random()%5);
            if (trial%13 == 0)
                std::fill(read.encoded[0].begin(), read.encoded[0].end(), BaseCode((trial/13)%4));
            read.encoded[1].clear();
            for (auto base : read.encoded[0]) {
                const auto code = static_cast<unsigned>(base);
                read.encoded[1].push_back(code < 4 ? BaseCode(code^3) : base);
            }
            read.encoded[2].clear();
            for (auto it = read.encoded[0].rbegin(); it != read.encoded[0].rend(); ++it) {
                const auto code = static_cast<unsigned>(*it);
                read.encoded[2].push_back(code < 4 ? BaseCode(code^3) : *it);
            }
            read.mates[0] = PreparedMate{length, length, {}, {{0}, {length}}, false};
            read.budget = ReadBudget{0, length, length, length};
            if (snapshot(checked(native.search(read))) != snapshot(checked(sparse.search(read))))
                throw std::runtime_error("dense/sparse prefix lookup changed seeds or SA rank intervals");
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
