#include "../../window/star_window.hpp"
#include "../../window/krinon_window.hpp"
#include "../../window/krinon_native_window.hpp"

#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>

using namespace krinon::star2711b;

namespace {
template<class T> T checked(Result<T> result) {
    if (auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
    return std::get<T>(std::move(result));
}
void checked(Status result) {
    if (auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
}
struct Reference final : IReferenceData {
    ReferenceMetadata metadata{{{ChromosomeId{0}, "a", GenomeOffset{0}, 512},
        {ChromosomeId{1}, "b", GenomeOffset{512}, 512}}, GenomeOffset{1024}, "test"};
    ReferenceView view() const override { return {{1}, "test", &metadata, nullptr, {}}; }
};
struct Source final : ISeedOccurrenceSource {
    OccurrenceSourceIdentity id{{1}, {0, 0}, {1}, "test",
        {SeedContract::Star2711bEquivalent, HitOrder::Star2711b, true, true, true, 1, "test"}};
    std::vector<SeedHit> hits;
    std::vector<std::vector<SeedHit>> sets;
    bool fail = false;
    mutable unsigned selected_visits = 0;
    const OccurrenceSourceIdentity& identity() const noexcept override { return id; }
    Result<std::unique_ptr<ISeedHitCursor>> open(OccurrenceHandle) const override {
        throw std::logic_error("visitor expected");
    }
    Status visit(OccurrenceHandle handle, const std::function<bool(const SeedHitView&)>& fn) const override {
        const auto& selected = sets.empty() ? hits : sets.at(handle.set.value);
        for (const auto& hit : selected) {
            if (!fn({hit.chromosome, hit.orientation, hit.visit_ordinal, hit.blocks})) break;
            if (fail) return Failure{ErrorKind::Input, Stage::Window, {}, 1, "injected failure"};
        }
        return std::monostate{};
    }
    Status visitSelectedBlocks(OccurrenceHandle handle, const SeedBlockSelection& selection,
        const std::function<bool(const SeedHitBlock&, Orientation)>& fn) const override {
        ++selected_visits;
        return ISeedOccurrenceSource::visitSelectedBlocks(handle, selection, fn);
    }
};
void checkSelectedAdapter() {
    Source source;
    source.hits = {{{0}, Orientation::Forward, 0,
        {{{0}, {0}, 5, MateId::First, JunctionId{1}}, {{5}, {1}, 5, MateId::First, JunctionId{1}}}},
        {{0}, Orientation::Reverse, 1, {{{10}, {2}, 5, MateId::Second, {}}}}};
    const OccurrenceHandle handle{{1}, {0}};
    std::array<std::uint16_t, 3> labels{42, 7, 7};
    SeedBlockSelection selection{{labels, labels}, 0, 42};
    std::vector<std::uint64_t> seen;
    checked(source.visitSelectedBlocks(handle, selection, [&](const SeedHitBlock& b, Orientation) {
        seen.push_back(b.genome_start.value); return false;
    }));
    if (seen != std::vector<std::uint64_t>{1}) throw std::runtime_error("adapter did not skip donor then stop at acceptor");
    labels = {7, 7, 7}; seen.clear();
    source.fail = true;
    checked(source.visitSelectedBlocks(handle, selection, [&](const SeedHitBlock& b, Orientation) {
        seen.push_back(b.genome_start.value); return false;
    }));
    if (seen != std::vector<std::uint64_t>{0}) throw std::runtime_error("adapter did not stop between junction sides");
    labels = {42, 42, 42}; seen.clear();
    const auto status = source.visitSelectedBlocks(handle, selection, [&](const SeedHitBlock& b, Orientation) {
        seen.push_back(b.genome_start.value); return true;
    });
    const auto* error = std::get_if<Failure>(&status);
    if (!seen.empty() || !error || error->kind != ErrorKind::Input || error->message != "injected failure")
        throw std::runtime_error("none-selected adapter suppressed source failure");
    source.fail = false;
    source.hits = {{{0}, static_cast<Orientation>(2), 0, {{{0}, {UINT64_MAX}, 5, MateId::First, {}}}}};
    checked(source.visitSelectedBlocks(handle, selection, [&](const SeedHitBlock&, Orientation) {
        seen.push_back(1); return true;
    }));
    if (seen.size() != 1) throw std::runtime_error("invalid orientation did not deliver conservatively");
}
std::string snapshot(const WindowBatch& batch) {
    std::ostringstream out;
    out << batch.generation.value << ':' << batch.markers.normal_early_stop
        << ':' << batch.markers.legacy_map_marker;
    for (const auto& w : batch.windows) {
        out << '|' << w.id.value << ',' << w.chromosome.value << ',' << int(w.orientation)
            << ',' << w.first_bin.value << ',' << w.last_bin_inclusive.value << ',' << w.alive
            << ',' << w.minimum_recordable_length << ',' << w.last_anchor.value_or(UINT64_MAX);
        for (const auto& s : w.seeds)
            out << ';' << s.read_start.value << ',' << s.genome_start.value << ',' << s.length
                << ',' << s.repeat_count << ',' << s.anchor << ',' << int(s.mate)
                << ',' << (s.sjdb ? s.sjdb->value : UINT64_MAX);
    }
    return out.str();
}

void checkKrinonOverlap(const IWindowBuilder& builder, const IWindowBuilder& baseline, const Reference& reference,
                       const MappingRead& read, SeedBatch& seeds, Source& source) {
    using Entry = std::array<std::uint64_t, 3>;
    struct Case {
        std::vector<Entry> input;
        std::uint64_t capacity;
    };
    const Case cases[]{
        // Keep the baseline's asymmetric endpoint and capacity semantics,
        // including reversed insertion order and full-capacity cases.
        {{{80,180,20},{60,160,40}}, 1},
        {{{80,180,20},{60,160,40}}, 2},
        {{{60,160,40},{80,180,20}}, 1},
        {{{80,180,20},{60,160,20}}, 2},
        {{{60,160,20},{80,180,20}}, 2},
        {{{70,170,10},{60,160,40}}, 2},
        {{{80,180,20},{60,260,40}}, 2},
    };
    seeds.markers = {};
    source.fail = false;
    for (const auto orientation : {Orientation::Forward, Orientation::Reverse}) {
        for (const auto& test : cases) {
            source.hits.clear();
            for (const auto& entry : test.input)
                source.hits.push_back({{0}, orientation, source.hits.size(),
                    {{{entry[0]}, {entry[1]}, entry[2], MateId::First, {}}}});
            WindowConfig config{50, 9, 0, 2, 9, 4, test.capacity, 100, 100, 0, 0};
            auto workspace = checked(builder.createWorkspace(config, reference.view(), {}, {}));
            WindowBatch result;
            checked(builder.build(read, seeds, reference.view(), config, *workspace, result));
            auto expected_workspace = checked(baseline.createWorkspace(config, reference.view(), {}, {}));
            WindowBatch expected;
            checked(baseline.build(read, seeds, reference.view(), config, *expected_workspace, expected));
            if (snapshot(result) != snapshot(expected))
                throw std::runtime_error("Krinon overlap endpoint or capacity differs from STAR");
        }
    }
}
}
int main(int argc, char** argv) {
    try {
        checkSelectedAdapter();
        auto reference = std::make_shared<Reference>();
        auto builder = checked(makeStarWindowBuilder(reference));
        auto alternative = argc == 1 ? checked(makeKrinonWindowBuilder(reference)) :
            checked(makeKrinonNativeWindowBuilder(reference, std::string_view(argv[1]) == "bitmap"));
        auto source = std::make_shared<Source>();
        MappingRead read{};
        read.budget.legacy_Lread = 100;
        SeedBatch seeds{};
        seeds.generation = {1}; seeds.delivery = source->id.delivery; seeds.occurrences = source;
        seeds.seeds.push_back({{{0}, {20}}, MateId::First, {1, CountPrecision::Exact}, {{1}, {0}}});
        std::mt19937 random(31);
        // Include capacity rollback, seed capacity early stop, both strands,
        // chromosome boundaries, merges and overlapping flanks.
        for (const auto distance : {0U, 1U, 9U, 65U, 130U})
        for (const auto capacity : {2U, 100U}) {
            WindowConfig config{50, 1, 0, 512, distance, 4, 4, 10, capacity, 0, 0};
            auto reused = checked(builder->createWorkspace(config, reference->view(), {}, {}));
            auto alternative_work = checked(alternative->createWorkspace(config, reference->view(), {}, {}));
            WindowBatch alternative_result;
            WindowBatch actual;
            for (unsigned iteration = 0; iteration < 400; ++iteration) {
                source->hits.clear();
                const auto count = iteration%13;
                for (unsigned i = 0; i < count; ++i) {
                    const auto bin = random()%512;
                    source->hits.push_back({ChromosomeId{bin < 256 ? 0U : 1U},
                        Orientation(i%2), i, {{{i*3}, {bin*2}, 20, MateId::First, {}}}});
                }
                // Also exercise a failed build after mutating the map.
                source->fail = iteration%11 == 0;
                WindowBatch unused;
                builder->build(read, seeds, reference->view(), config, *reused, unused);
                alternative->build(read, seeds, reference->view(), config, *alternative_work, alternative_result);
                source->fail = false;
                if (iteration%3 == 0) { reused->reset(); reused->reset(); alternative_work->reset(); alternative_work->reset(); }
                seeds.markers.normal_early_stop = iteration%7 == 0;
                auto fresh = checked(builder->createWorkspace(config, reference->view(), {}, {}));
                WindowBatch expected;
                checked(builder->build(read, seeds, reference->view(), config, *reused, actual));
                checked(builder->build(read, seeds, reference->view(), config, *fresh, expected));
                checked(alternative->build(read, seeds, reference->view(), config, *alternative_work, alternative_result));
                if (snapshot(alternative_result) != snapshot(expected))
                    throw std::runtime_error("Krinon window differs at iteration " + std::to_string(iteration));
                if (snapshot(actual) != snapshot(expected))
                    throw std::runtime_error("window workspace retained previous read state");
            }
        }
        // STAR replacement ordering: move left/right/in place, and insert
        // after existing equal starts. The longer seed must actually overlap
        // under STAR's endpoint test (containing an old seed is not sufficient).
        seeds.markers = {};
        WindowConfig config{50, 9, 0, 2, 9, 4, 4, 100, 100, 0, 0};
        auto workspace = checked(builder->createWorkspace(config, reference->view(), {}, {}));
        auto replacement = [&](std::initializer_list<std::array<std::uint64_t, 3>> input,
                               std::initializer_list<std::array<std::uint64_t, 3>> expected) {
            source->hits.clear();
            for (const auto& value : input)
                source->hits.push_back({{0}, Orientation::Forward, source->hits.size(),
                    {{{value[0]}, {value[1]}, value[2], MateId::First, {}}}});
            WindowBatch result;
            checked(builder->build(read, seeds, reference->view(), config, *workspace, result));
            std::vector<std::array<std::uint64_t, 3>> actual;
            for (const auto& window : result.windows)
                for (const auto& seed : window.seeds)
                    actual.push_back({seed.read_start.value, seed.genome_start.value, seed.length});
            if (actual != std::vector<std::array<std::uint64_t, 3>>(expected))
                throw std::runtime_error("STAR overlapping seed replacement order changed");
        };
        replacement({{30,130,10},{20,220,5},{15,115,20}}, {{15,115,20},{20,220,5}});
        replacement({{10,110,30},{15,215,5},{20,120,40}}, {{15,215,5},{20,120,40}});
        replacement({{20,120,10},{30,230,5},{20,120,20}}, {{20,120,20},{30,230,5}});
        replacement({{25,125,10},{20,220,5},{20,320,5},{20,120,12}},
                    {{20,220,5},{20,320,5},{20,120,12}});
        checkKrinonOverlap(*alternative, *builder, *reference, read, seeds, *source);
        // Anchor pass stops at the acceptor, but distribution must still see
        // the later hit that falls into the already-created donor window.
        {
            source->hits = {
                {{0},Orientation::Forward,0,{
                    {{0},{32},10,MateId::First,JunctionId{1}},
                    {{10},{256},10,MateId::First,JunctionId{1}}}},
                {{0},Orientation::Forward,1,{
                    {{20},{34},15,MateId::First,{}}}}
            };
            seeds.markers={};
            WindowConfig split{50,4,0,64,0,0,50,10,2,0,0};
            auto work=checked(alternative->createWorkspace(split,reference->view(),{},{}));
            auto base=checked(builder->createWorkspace(split,reference->view(),{},{}));
            WindowBatch actual,expected;
            const auto selected_before = source->selected_visits;
            checked(builder->build(read,seeds,reference->view(),split,*base,expected));
            checked(alternative->build(read,seeds,reference->view(),split,*work,actual));
            if(snapshot(actual)!=snapshot(expected) || actual.windows.size()!=1 || actual.windows[0].seeds.size()!=2 ||
               source->selected_visits != selected_before + 1)
                throw std::runtime_error("partial anchor stream lost a later donor-window hit");
        }
        // Dense windows: ties, multiple diagonals, junctions, mixed multiplicity,
        // pruning, and repeatedly shrinking/growing the number of windows.
        for (const auto seed_cap : {1U, 4U, 16U, 50U}) {
            WindowConfig dense{50, 4, 0, 64, 9, 4, seed_cap, 10, 100, 0, 0};
            auto work = checked(alternative->createWorkspace(dense, reference->view(), {}, {}));
            WindowBatch actual;
            for (unsigned iteration=0; iteration<600; ++iteration) {
                source->sets.clear(); seeds.seeds.clear(); seeds.markers={};
                const auto count=1+random()%60;
                for (unsigned i=0; i<count; ++i) {
                    source->sets.emplace_back();
                    const auto mult=(i%3==0 ? 51U : 1U);
                    seeds.seeds.push_back({{{0},{20}},MateId::First,{mult,CountPrecision::Exact},{{1},{i}}});
                    for (unsigned j=0,n=random()%5; j<n; ++j) {
                        const auto r=random()%75, len=1+random()%25;
                        const auto g=r+100+(random()%4)*20;
                        const auto mate=MateId(random()%2);
                        std::optional<JunctionId> sj;
                        if (random()%4==0) sj=JunctionId{random()%3};
                        source->sets.back().push_back({{0},Orientation(random()%2),j,
                            {{{r},{g},len,mate,sj}}});
                        if (random()%5==0) source->sets.back().back().blocks.push_back(
                            {{r+len},{g+80},5,mate,sj});
                    }
                }
                read.budget.legacy_Lread=110;
                auto fresh=checked(builder->createWorkspace(dense,reference->view(),{},{}));
                WindowBatch expected;
                checked(builder->build(read,seeds,reference->view(),dense,*fresh,expected));
                checked(alternative->build(read,seeds,reference->view(),dense,*work,actual));
                if(snapshot(actual)!=snapshot(expected))
                    throw std::runtime_error("dense window mismatch cap="+std::to_string(seed_cap)+" iteration="+std::to_string(iteration));
            }
        }

        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
