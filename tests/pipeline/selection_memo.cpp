#include "../../pipeline/single_end/selection_memo.hpp"
#include <thread>
#include <chrono>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include "../../reads/fastq_prepare.hpp"
#include "../../runtime/defaults.hpp"
#include "../../sam/star_single.hpp"
#include "../../selection/star_select.hpp"
#include "../../runtime/single_runner.hpp"

using namespace krinon::star2711b;

static_assert(!std::is_convertible_v<SingleMappingRead, PairedMappingRead>);
static_assert(!std::is_convertible_v<PairedMappingRead, SingleMappingRead>);

namespace {
template<class T> T take(Result<T> result) {
    if (const auto* failure = std::get_if<Failure>(&result))
        throw std::runtime_error(failure->message);
    return std::get<T>(std::move(result));
}

class TestReference final : public IReferenceData, public IReferenceSequence {
    ReferenceMetadata metadata{{Chromosome{ChromosomeId{0}, "chr1", GenomeOffset{0}, 1200}},
                               GenomeOffset{1200}, "test"};
public:
    ReferenceView view() const override { return {{1}, "test", &metadata, this, {}}; }
    Result<SequenceWindow> pin(GenomeRange) const override {
        throw std::runtime_error("unmapped read accessed the reference");
    }
};

class TestMapper final : public ISingleCandidateMapper {
public:
    mutable unsigned calls = 0;
    struct Workspace final : StageWorkspace {
        WorkspaceIdentity id{"test", 1, "test"};
        const WorkspaceIdentity& identity() const noexcept override { return id; }
        void reset() noexcept override {}
    };
public:
    std::string_view backendId() const noexcept override { return "test"; }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget&) const override {
        return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>());
    }
    Status mapSingle(const SingleMappingRead& read, StageWorkspace&, CandidateSet& out) const override {
        ++calls;
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        if (read.view().budget.legacy_Lread == 150) {
            // The selected subset starts after candidate 0. Preserve the original sparse IDs,
            // order, orientations and primary flag through a cache round trip.
            out.best = CandidateId{1};
            out.windows.push_back({WindowId{0}, {CandidateId{0}, CandidateId{2}, CandidateId{1}}});
            for (unsigned i = 0; i < 3; ++i) {
                AlignmentCandidate candidate{};
                candidate.id = CandidateId{i};
                candidate.chromosome = ChromosomeId{0};
                candidate.orientation = candidate.original_read_orientation =
                    i == 2 ? Orientation::Reverse : Orientation::Forward;
                candidate.genome_start = GenomeOffset{200 * i};
                candidate.genome_length = candidate.read_length = 150;
                candidate.blocks = {{{0}, {200 * i}, 150, MateId::First, {}}};
                candidate.metrics.score = i == 0 ? 80 : 148;
                candidate.metrics.matches = candidate.metrics.mapped_length = 150;
                out.candidates.push_back(std::move(candidate));
            }
        }
        return std::monostate{};
    }
};

void checkRing() {
    SelectionMemo memo(10, 64);
    resolved_detail::ValueBuffer out;
    const std::byte data[] = {std::byte{7}, std::byte{11}};
    SelectionMemo::Key key{"ACGT", 1, 23};
    memo.insert(key, data);
    if (memo.lookup(key, out) != 2 || out[1] != data[1] ||
        memo.lookup({"ACTG", 1, 23}, out) || memo.lookup({"ACGT", 0, 23}, out))
        throw std::runtime_error("cache key was not verified");
    memo.insert({"AAAA", 1, 279}, data);
    memo.insert({"TTTT", 1, 535}, data);
    if (memo.lookup(key, out) || memo.lookup({"AAAA", 1, 279}, out) != 2)
        throw std::runtime_error("ring overwrite invalidated the wrong key");
    std::vector<std::jthread> threads;
    for (unsigned i = 0; i < 8; ++i) {
        threads.emplace_back([&, i] {
            resolved_detail::ValueBuffer bytes;
            const std::byte value[] = {std::byte(i)};
            const std::string bases(5, char('A' + i));
            SelectionMemo::Key same_slot{bases, 1, 23};
            for (unsigned j = 0; j < 2000; ++j) {
                memo.insert(same_slot, value);
                if (memo.lookup(same_slot, bytes) && bytes[0] != value[0])
                    throw std::runtime_error("concurrent cache collision");
            }
        });
    }
}
} // namespace

int main() {
    checkRing();
    const auto reference = std::make_shared<TestReference>();
    const auto mapper = std::make_shared<TestMapper>();
    SingleKernelBundle bundle{mapper, makeStarAlignmentSelector(), makeStarSingleSamProjector()};
    SinglePipelineConfig config{};
    config.sam = defaultStarSamConfig();
    config.select = defaultStarSelectionConfig();
    auto pipeline = take(composeMemoizedFastqPipeline(reference, bundle, config));
    auto workspace = take(pipeline->createWorkspace({}));
    LegacyRandomState random{};
    const auto run = [&](const char* name, const char* bases, const char* quality, unsigned id) {
        return take(pipeline->computeSingle(prepareSingleFastq(name, bases, quality, id), *workspace, random));
    };
    run("@first", "ACGT", "1234", 1);
    const auto second = run("@second", "ACGT", "4321", 2);
    const auto& record = second.output.records.at(0);
    if (mapper->calls != 1 || record.qname != "second" || record.quality != "4321" ||
        second.fragment.ordinal != 2 || second.statistics.unmapped_all != 1)
        throw std::runtime_error("reused read lost current SAM data or statistics");
    run("@second", "ACGA", "ABCD", 3);
    if (mapper->calls != 2) throw std::runtime_error("different read shared a result");
    const std::string bases(150, 'A'), first(150, 'I');
    const std::string quality = "AB" + std::string(148, 'H');
    run("@original", bases.c_str(), first.c_str(), 4);
    const auto hit = run("@repeat", bases.c_str(), quality.c_str(), 5);
    const auto& records = hit.output.records;
    if (mapper->calls != 3 || records.size() != 2 || records[0].position_1based != 401 ||
        records[1].position_1based != 201 || !(records[0].flag & 256) || (records[1].flag & 256) ||
        records[0].sequence != std::string(150, 'T') || records[1].sequence != bases ||
        records[0].quality != std::string(quality.rbegin(), quality.rend()) ||
        records[1].quality != quality || records[0].qname != "repeat" || records[1].qname != "repeat")
        throw std::runtime_error("multi-location cached SAM did not preserve order and current quality");
    config.select.outMultimapperOrder = "Random";
    if (!std::holds_alternative<Failure>(composeMemoizedFastqPipeline(reference, bundle, config)))
        throw std::runtime_error("random order admitted");
}
