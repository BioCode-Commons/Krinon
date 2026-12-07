#include "../../window/krinon_window.hpp"
#include "../../window/krinon_native_window.hpp"
#include "../../seed_search/sa_delivery_native.hpp"
#include "../../runtime/mapping_backends.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>

using namespace krinon::star2711b;
namespace {
template<class T> T checked(Result<T> result) {
    if (const auto* f = std::get_if<Failure>(&result)) throw std::runtime_error(f->message);
    return std::get<T>(std::move(result));
}
void checked(Status result) {
    if (const auto* f = std::get_if<Failure>(&result)) throw std::runtime_error(f->message);
}
std::string statusText(const Status& status) {
    if (const auto* f = std::get_if<Failure>(&status)) {
        std::ostringstream s;
        s << unsigned(f->kind) << ':' << unsigned(f->stage) << ':' << f->legacy_exit_code << ':' << f->message;
        if (f->fragment) s << ':' << f->fragment->file_group << ':' << f->fragment->ordinal;
        return s.str();
    }
    return "success";
}
std::string snapshot(const WindowBatch& batch) {
    std::ostringstream s;
    s << batch.generation.value << ':' << batch.markers.normal_early_stop << ':' << batch.markers.legacy_map_marker;
    for (const auto& d : batch.markers.diagnostics)
        s << '~' << unsigned(d.level) << ',' << unsigned(d.stage) << ',' << d.source << ','
          << d.line.value_or(UINT64_MAX) << ',' << d.code << ',' << d.message;
    for (const auto& w : batch.windows) {
        s << '|' << w.id.value << ',' << w.chromosome.value << ',' << unsigned(w.orientation)
          << ',' << w.first_bin.value << ',' << w.last_bin_inclusive.value << ',' << w.alive
          << ',' << w.minimum_recordable_length << ',' << w.last_anchor.value_or(UINT64_MAX);
        for (const auto& b : w.seeds)
            s << ';' << b.read_start.value << ',' << b.genome_start.value << ',' << b.length
              << ',' << b.repeat_count << ',' << b.anchor << ',' << unsigned(b.mate) << ',' << b.sjdb.encoded();
    }
    return s.str();
}
struct FixedSearch final : ISuffixSeedSearch {
    std::vector<SuffixSeedPiece> pieces;
    Status search(const MappingRead&, SuffixSeedSearchResult& out) const override {
        out.pieces = pieces; out.splits.clear(); out.map_marker = 0;
        return std::monostate{};
    }
};
struct Fixture {
    std::shared_ptr<const GenomeReferenceData> reference;
    std::shared_ptr<const SuffixArrayIndex> index;
    std::shared_ptr<const ISeedFinder> finder;
    std::unique_ptr<StageWorkspace> seed_work;
    FixedSearch* search;
    MappingRead read{};
    SeedBatch seeds;
    std::uint64_t real_ranks, junction_rank;
    explicit Fixture(bool packed33, std::uint64_t real = 4096) {
        auto storage = std::make_shared<GenomeStorage>();
        storage->sequence_storage = std::make_shared<const std::vector<BaseCode>>(real, BaseCode(0));
        storage->forward = *storage->sequence_storage;
        storage->chromosome_bin_bits = 4;
        storage->metadata = {{{{0}, "first", {0}, real/2}, {{1}, "second", {real/2}, real-real/2}}, {real}, "native-test"};
        std::vector<SjdbEntry> junctions(3);
        for (unsigned i = 0; i < 3; ++i) {
            auto& j = junctions[i]; j.id = JunctionId{i};
            j.donor_sequence_begin = GenomeOffset{32 + 64*i};
            j.acceptor_sequence_begin = GenomeOffset{real/2 + 64*i};
        }
        constexpr std::uint64_t overhang = 32, synthetic = 3*65;
        reference = std::make_shared<GenomeReferenceData>(storage, junctions,
            std::vector<BaseCode>(synthetic, BaseCode(0)), overhang);
        std::vector<std::uint64_t> positions;
        // All positions remain inside real text for lengths up to 31. The last
        // bin and final partial bitmap word are represented by its predecessor.
        for (std::uint64_t start = 0; start + 32 < real; start += 16) positions.push_back(start);
        real_ranks = positions.size();
        for (std::uint64_t start = 0; start + 32 < real; start += 16) positions.push_back(real + 20 + start);
        junction_rank = positions.size();
        const auto forward_synthetic = 2*real + 40;
        for (std::uint64_t j = 0; j < 2; ++j)
            for (std::uint64_t within : {0U, 24U, 31U, 32U}) {
                positions.push_back(forward_synthetic + j*65 + within);
                positions.push_back(forward_synthetic + synthetic + 20 + j*65 + within);
            }
        positions.push_back(2); // Later hit inside the first anchor bin, after an early stop.
        auto packed = PackedSuffixArray::zeroed(positions.size(), packed33 ? 33 : 20);
        for (std::size_t i = 0; i < positions.size(); ++i) packed.set(i, positions[i]);
        index = std::make_shared<SuffixArrayIndex>(SearchIndexIdentity{}, reference, std::filesystem::path{},
            "native-window-test", 0, 0, 2*(real+synthetic)+80, std::move(packed), std::vector<PrefixRange>{}, StarPrefixIndex{}, false);
        auto fixed = std::make_unique<FixedSearch>(); search = fixed.get();
        auto plan = std::make_shared<SeedSearchPlan>();
        plan->delivery = {SeedContract::Star2711bEquivalent, HitOrder::BackendNative, true, true, true, 1, "native-test"};
        finder = makeSuffixSeedFinder(index, reference, plan, std::move(fixed), "fixed-native-window-test");
        seed_work = checked(finder->createWorkspace({}, {}));
        read.budget.legacy_Lread = 151;
        read.mates = {{75,75,{},{{0},{75}},false}, {75,75,{},{{76},{151}},true}};
    }
    void publish() { checked(finder->find(read, *seed_work, seeds)); }
    WindowConfig config() const { return {50,4,0,reference->storage().forward.size()/16+1,4,2,50,10,1000,0,0}; }
};

// Hide native capability without changing ordered transport, then inject an
// error after a successful callback. A cancelling callback must suppress it.
struct FailingFallback final : ISeedOccurrenceSource {
    std::shared_ptr<const ISeedOccurrenceSource> base;
    unsigned after = 1;
    mutable unsigned delivered = 0;
    const OccurrenceSourceIdentity& identity() const noexcept override { return base->identity(); }
    Result<std::unique_ptr<ISeedHitCursor>> open(OccurrenceHandle h) const override { return base->open(h); }
    Status visitBlocks(OccurrenceHandle h, const std::function<bool(const SeedHitBlock&, Orientation)>& cb) const override {
        bool failed = false;
        auto status = base->visitBlocks(h, [&](const SeedHitBlock& b, Orientation o) {
            ++delivered;
            if (!cb(b, o)) return false;
            if (after && delivered == after) { failed = true; return false; }
            return true;
        });
        if (failed) return Failure{ErrorKind::Input, Stage::Seed, FragmentId{1,2}, 7, "injected fallback error"};
        return status;
    }
};
void selectionEdges() {
    std::array<std::vector<std::uint16_t>,2> labels;
    std::array<std::vector<std::uint64_t>,2> bits;
    for (unsigned strand = 0; strand < 2; ++strand) {
        labels[strand].assign(131, UINT16_MAX); bits[strand].assign(3, 0);
        for (auto bin : {0U,63U,64U,127U,128U,130U}) {
            labels[strand][bin] = 42;
            bits[strand][bin/64] |= std::uint64_t{1} << (bin%64);
        }
    }
    const SeedBlockSelection fallback{{labels[0],labels[1]},2,UINT16_MAX};
    const NativeSeedBlockSelection original{fallback,{bits[0],bits[1]}};
    for (unsigned mode = 0; mode < 9; ++mode) {
        auto selected = original;
        if (mode == 1) selected.presence[0] = {};
        if (mode == 2) selected.presence[1] = selected.presence[1].first(2);
        if (mode == 3) selected.fallback.labels[0] = {};
        if (mode == 4) selected.fallback.bin_shift = 64;
        if (mode == 5) selected.fallback.bin_shift = 65;
        if (mode == 6) selected.fallback.labels[1] = selected.fallback.labels[1].first(1);
        if (mode == 7) selected.presence = {};
        if (mode == 8) selected.fallback.labels = {};
        const PreparedNativeSeedBlockSelection prepared(selected);
        for (unsigned orientation = 0; orientation < 4; ++orientation)
            for (std::uint64_t start = 0; start < 550; ++start) {
                const auto expected = selected.includes({start}, Orientation(orientation));
                if (expected != selected.fallback.includes({start}, Orientation(orientation)) ||
                    prepared.includes({start}, Orientation(orientation)) != expected)
                    throw std::runtime_error("prepared bitmap fallback or word boundary mismatch");
            }
    }
}
void selectionFactory(const ReferenceLease& reference) {
    const char* previous = std::getenv("KRINON_WINDOW_IMPL");
    const std::optional<std::string> saved = previous ? std::optional<std::string>(previous) : std::nullopt;
    unsetenv("KRINON_WINDOW_IMPL");
    if (checked(bindWindowBackend("krinon",reference))->backendId() != "krinon-window-v1") throw std::runtime_error("default changed");
    for (auto mode : {"legacy", "native", "native-bitmap", "invalid", ""}) {
        setenv("KRINON_WINDOW_IMPL", mode, 1);
        auto result = bindWindowBackend("krinon",reference);
        if (std::string_view(mode) == "invalid" || !*mode) {
            const auto* error = std::get_if<Failure>(&result);
            if (!error || error->kind != ErrorKind::Config) throw std::runtime_error("invalid window mode accepted");
        } else if (std::holds_alternative<Failure>(result)) throw std::runtime_error("valid mode rejected");
    }
    if (saved) setenv("KRINON_WINDOW_IMPL", saved->c_str(), 1); else unsetenv("KRINON_WINDOW_IMPL");
}
std::array<std::shared_ptr<const IWindowBuilder>,3> builders(const ReferenceLease& reference) {
    return {checked(makeKrinonWindowBuilder(reference)),checked(makeKrinonNativeWindowBuilder(reference,false)),
        checked(makeKrinonNativeWindowBuilder(reference,true))};
}
void differential() {
    selectionEdges();
    std::mt19937_64 random(912745);
    std::uint64_t cases = 0;
    for (bool packed33 : {false,true}) {
        Fixture fixture(packed33);
        selectionFactory(fixture.reference);
        auto modes = builders(fixture.reference);
        {
            fixture.search->pieces = {{0,8,0,1,0,fixture.index->suffixArray().size()-1,0}};
            fixture.publish();
            auto config = fixture.config();
            config.winAnchorDistNbins = config.winFlankNbins = 0;
            config.alignWindowsPerReadNmax = 2;
            for (unsigned seed_cap : {50U,1U}) {
                config.seedPerWindowNmax = seed_cap;
                std::string expected;
                for (unsigned mode = 0; mode < 3; ++mode) {
                    auto work = checked(modes[mode]->createWorkspace(config,fixture.reference->view(),{},{}));
                    WindowBatch out;
                    checked(modes[mode]->build(fixture.read,fixture.seeds,fixture.reference->view(),config,*work,out));
                    if (mode == 0) expected = snapshot(out);
                    else if (snapshot(out) != expected) throw std::runtime_error("native partial-cache full replay differs");
                    if (seed_cap == 50 && (out.windows.size()!=1 || out.windows[0].seeds.size()!=2))
                        throw std::runtime_error("partial replay did not retain late same-bin block");
                    if (seed_cap == 1 && (!out.windows.empty() || out.markers.legacy_map_marker!=999905 || !out.markers.normal_early_stop))
                        throw std::runtime_error("native capacity marker changed");
                }
            }
        }
        for (unsigned variant = 0; variant < 8; ++variant) {
            auto config = fixture.config();
            config.winAnchorDistNbins = std::array{0U,1U,4U,9U,64U,130U,0U,4U}[variant];
            config.winFlankNbins = variant % 4;
            config.alignWindowsPerReadNmax = variant%3 == 0 ? 2 : 100;
            config.seedPerWindowNmax = std::array{1U,2U,4U,8U,16U,50U,4U,50U}[variant];
            std::array<std::unique_ptr<StageWorkspace>,3> work;
            std::array<std::array<WindowBatch,2>,3> output;
            for (unsigned mode=0;mode<3;++mode) work[mode]=checked(modes[mode]->createWorkspace(config,fixture.reference->view(),{},{}));
            for (unsigned iteration=0;iteration<600;++iteration) {
                fixture.search->pieces.clear();
                const auto count = iteration%35;
                for (unsigned piece=0;piece<count;++piece) {
                    const auto first = random()%fixture.index->suffixArray().size();
                    const auto end = std::min<std::uint64_t>(fixture.index->suffixArray().size()-1,first+random()%12);
                    fixture.search->pieces.push_back({random()%110,1+random()%31,random()%2,piece%3==0?100U:1U,first,end,random()%2});
                }
                // Ensure both SJ sides and word boundaries are repeatedly hit.
                if (iteration%7==0) fixture.search->pieces.push_back({10,8,iteration%2,1,fixture.junction_rank,fixture.index->suffixArray().size()-1,1});
                fixture.read.revert_strand=iteration%2;
                fixture.publish();
                if (iteration%19==0) fixture.seeds.markers={999901,true};
                if (iteration%23==0) fixture.seeds.markers.diagnostics.push_back(
                    {Diagnostic::Level::Warning,Stage::Seed,"fixture",42,"test-code","test-marker"});
                if (iteration%11==0) for (auto& w:work) { w->reset();w->reset(); }
                const auto slot=iteration%2;
                for (unsigned mode=0;mode<3;++mode) {
                    checked(modes[mode]->build(fixture.read,fixture.seeds,fixture.reference->view(),config,*work[mode],output[mode][slot]));
                    if (snapshot(output[mode][slot])!=snapshot(output[0][slot]))
                        throw std::runtime_error("native full-batch difference variant="+std::to_string(variant)+" iteration="+std::to_string(iteration));
                }
                ++cases;
            }
        }
        // A retained source remains valid after find/reclaim and workspace
        // destruction. Builders may not retain a view from the previous build.
        fixture.search->pieces={{0,8,0,1,0,2,0},{8,8,1,100,0,fixture.index->suffixArray().size()-1,1}};
        fixture.publish(); auto retained=fixture.seeds;
        auto cursor=checked(retained.occurrences->open(retained.seeds[0].occurrences));
        fixture.search->pieces.clear(); fixture.publish(); fixture.seed_work.reset(); fixture.finder.reset();
        auto config=fixture.config();
        std::array<WindowBatch,3> outputs;
        for (unsigned mode=0;mode<3;++mode) {
            auto work=checked(modes[mode]->createWorkspace(config,fixture.reference->view(),{},{}));
            checked(modes[mode]->build(fixture.read,retained,fixture.reference->view(),config,*work,outputs[mode]));
            if(snapshot(outputs[mode])!=snapshot(outputs[0]))throw std::runtime_error("retained native build changed");
        }
        auto fallback=std::make_shared<FailingFallback>();fallback->base=retained.occurrences;
        retained.occurrences=fallback;
        for (unsigned after : {0U,1U,2U,3U,10U}) {
            std::string wanted;
            for (unsigned mode=0;mode<3;++mode) {
                fallback->after=after;fallback->delivered=0;
                auto work=checked(modes[mode]->createWorkspace(config,fixture.reference->view(),{},{}));
                WindowBatch out;
                auto status=modes[mode]->build(fixture.read,retained,fixture.reference->view(),config,*work,out);
                auto actual=statusText(status)+"|"+snapshot(out)+"|"+std::to_string(fallback->delivered);
                if(mode==0)wanted=actual;else if(actual!=wanted)throw std::runtime_error("fallback failure/cancellation differs");
                fallback->after=0;fallback->delivered=0;
                checked(modes[mode]->build(fixture.read,retained,fixture.reference->view(),config,*work,out));
                if(snapshot(out)!=snapshot(outputs[0]))throw std::runtime_error("failure reset retained stale bitmap/owners");
            }
        }
        retained.occurrences.reset();fallback.reset();
        SeedHitPage page;checked(cursor->next(100,page));if(page.hits.empty())throw std::runtime_error("native window disturbed cursor ownership");
    }
    std::cout<<cases<<" full WindowBatch cases, boundary/fallback/lifetime checks passed\n";
}
void benchmark() {
    Fixture fixture(true,131072);
    auto modes=builders(fixture.reference);
    const char* names[]={"legacy","native","native-bitmap"};
    for (unsigned scenario=0;scenario<6;++scenario) {
        auto config=fixture.config(); config.alignWindowsPerReadNmax=10000;config.seedPerWindowNmax=1000;
        config.winAnchorDistNbins=scenario==2?9:0;config.winFlankNbins=scenario==2?4:0;
        auto& pieces=fixture.search->pieces;pieces.clear();
        if(scenario==0) pieces={{0,16,0,1,5,5,0},{20,16,0,100,5,7,0}};
        if(scenario==1) for(unsigned i=0;i<64;++i)pieces.push_back({i%100,16,i%2,1,i*3,i*3+1,i%2});
        if(scenario>=2 && scenario<=4) {
            const unsigned anchors=scenario==2?64:scenario==3?4:1;
            for(unsigned i=0;i<anchors;++i)pieces.push_back({0,16,0,1,i*113,i*113,0});
            pieces.push_back({20,16,0,100,0,fixture.real_ranks-1,0});
            pieces.push_back({40,16,1,100,fixture.real_ranks,fixture.junction_rank-1,1});
        }
        if(scenario==5) {
            pieces={{0,16,0,1,fixture.junction_rank,fixture.index->suffixArray().size()-1,0},
                {20,16,1,100,fixture.junction_rank,fixture.index->suffixArray().size()-1,1}};
        }
        fixture.publish();
        std::string expected;
        for(unsigned mode=0;mode<3;++mode) {
            auto work=checked(modes[mode]->createWorkspace(config,fixture.reference->view(),{},{}));
            WindowBatch out;
            checked(modes[mode]->build(fixture.read,fixture.seeds,fixture.reference->view(),config,*work,out));
            if(mode==0)expected=snapshot(out);else if(snapshot(out)!=expected)throw std::runtime_error("benchmark outputs differ");
            for(unsigned warm=0;warm<100;++warm)checked(modes[mode]->build(fixture.read,fixture.seeds,fixture.reference->view(),config,*work,out));
            for(unsigned repeat=0;repeat<5;++repeat) {
                const unsigned iterations=scenario>=2&&scenario<=4?2000:10000;
                std::uint64_t checksum=0;
                const auto start=std::chrono::steady_clock::now();
                for(unsigned iteration=0;iteration<iterations;++iteration) {
                    asm volatile("" : : "g"(&fixture.seeds), "g"(&out) : "memory");
                    checked(modes[mode]->build(fixture.read,fixture.seeds,fixture.reference->view(),config,*work,out));
                    checksum+=out.windows.size();
                    if(!out.windows.empty())checksum+=out.windows.front().seeds.size()+out.windows.back().seeds.size();
                }
                const auto ns=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count()/iterations;
                if(snapshot(out)!=expected)throw std::runtime_error("benchmark reuse changed result");
                std::cout<<"build scenario="<<scenario<<" mode="<<names[mode]<<" repeat="<<repeat<<" ns="<<ns<<" checksum="<<checksum<<'\n';
            }
        }
    }
}
}
int main(int argc,char** argv) {
    try {
        if(argc==2&&std::string_view(argv[1])=="--benchmark")benchmark();else differential();
        return 0;
    } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
