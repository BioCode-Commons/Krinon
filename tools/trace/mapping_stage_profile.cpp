#include "../../runtime/mapping_backends.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/alignment_scheduler.hpp"
#include "../../reference/genome.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../splice_junction/star_junction.hpp"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <vector>

using namespace krinon::star2711b;
namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point started) { return std::chrono::duration<double>(Clock::now() - started).count(); }
template<class T> T checked(Result<T> result) {
    if (const auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
    return std::get<T>(std::move(result));
}
void checked(Status result) {
    if (const auto* error = std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
}
struct WorkerSummary {
    std::array<double,4> seconds{};
    std::uint64_t fragments = 0, candidates = 0;
    double longest_stitch_seconds = 0;
    std::uint64_t longest_stitch_fragment = 0, longest_stitch_windows = 0, longest_stitch_max_seeds = 0;
};
struct Totals {
    std::mutex mutex;
    std::array<double,4> seconds{};
    std::uint64_t candidates = 0;
    std::vector<WorkerSummary> workers;
};
class Workspace final : public StageWorkspace {
public:
    explicit Workspace(Totals& totals) : totals(totals) {}
    ~Workspace() override {
        std::lock_guard lock(totals.mutex);
        for (unsigned i = 0; i < profile.seconds.size(); ++i) totals.seconds[i] += profile.seconds[i];
        totals.candidates += profile.candidates;
        totals.workers.push_back(profile);
    }
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override {}
    std::unique_ptr<StageWorkspace> seed, window, stitch;
    SeedBatch seeds;
    WindowBatch windows;
    CandidateSet candidates;
    WorkerSummary profile;
private:
    Totals& totals;
    WorkspaceIdentity identity_{"mapping-stage-profile",1,""};
};
class DiscardOutput final : public IOutputSink {
public:
    Status begin(std::span<const std::byte>) override { return std::monostate{}; }
    Status submit(OutputBatch&&) override { return std::monostate{}; }
    Status finish(std::span<const std::byte>, const WorkerStatistics&) override { return std::monostate{}; }
    void cancel() noexcept override {}
};
}

int main(int argc, char** argv) {
    try {
        std::filesystem::path directory, output;
        std::vector<std::filesystem::path> reads;
        MappingBackendOptions backends;
        unsigned threads = 1;
        std::string io = "pread";
        for (int i = 1; i < argc; ++i) {
            const std::string_view flag(argv[i]);
            if (flag == "--help") {
                std::cout << "mapping-stage-profile --genomeDir DIR --readFilesIn MATE1 [MATE2] --output JSON "
                    "[--runThreadN N] [--seed-backend star|krinon] [--window-backend star|krinon] "
                    "[--stitch-backend star|krinon] [--io-backend pread|mmap|buffered]\n";
                return 0;
            }
            if (++i == argc) throw std::runtime_error("missing option value");
            if (flag == "--genomeDir") directory = argv[i];
            else if (flag == "--output") output = argv[i];
            else if (flag == "--runThreadN") threads = std::stoul(argv[i]);
            else if (flag == "--seed-backend") backends.seed = argv[i];
            else if (flag == "--window-backend") backends.window = argv[i];
            else if (flag == "--stitch-backend") backends.stitch = argv[i];
            else if (flag == "--io-backend") io = argv[i];
            else if (flag == "--readFilesIn") {
                reads.emplace_back(argv[i]);
                if (i + 1 < argc && !std::string_view(argv[i+1]).starts_with("--")) reads.emplace_back(argv[++i]);
            } else throw std::runtime_error("unknown profiling option");
        }
        if (directory.empty() || reads.empty() || output.empty()) throw std::runtime_error("index, reads and output are required");
        const auto loading = Clock::now();
        auto reference = checked(loadGenomeReference(directory));
        const auto view = reference->view();
        const auto reference_seconds = elapsed(loading);
        auto init_clock = Clock::now();
        SuffixArrayIndexBackend index_backend({}, backends.seed != "krinon");
        auto index = checked(index_backend.load({"krinon-sa",directory/"index.sa",{}},reference));
        const auto index_seconds = elapsed(init_clock);
        init_clock = Clock::now();
        auto plan = std::make_shared<SeedSearchPlan>(SeedSearchPlan{
            {SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)},
            {},defaultStarSeedConfig(),{}});
        auto finder = checked(bindSeedBackend(backends.seed,directory,index,reference,plan));
        const auto seed_bind_seconds = elapsed(init_clock);
        init_clock = Clock::now();
        auto builder = checked(bindWindowBackend(backends.window,reference));
        const bool paired = reads.size() == 2;
        auto single = paired ? std::shared_ptr<const ISingleStitcher>{} : checked(bindSingleStitchBackend(backends.stitch,reference));
        auto pair = paired ? checked(bindPairedStitchBackend(backends.stitch,reference)) : std::shared_ptr<const IPairedStitcher>{};
        const auto bits = std::min<std::uint32_t>(16,reference->storage().chromosome_bin_bits);
        const WindowConfig window_config{50,bits,reference->storage().chromosome_bin_bits-bits,
            (reference->storage().forward.size()+reference->synthetic().size())/(1ULL<<bits)+1,9,4,50,10,10000,0,0};
        const auto single_config = defaultStarSingleStitchConfig();
        const auto pair_config = defaultStarPairedStitchConfig();
        const auto score = defaultStarScoreConfig();
        const CompatibilityLimits limits{650,1024,20,10000,255};
        const WorkspaceBudget budget{UINT64_MAX,128};
        InputSpec spec{paired ? Layout::PE : Layout::SE, {}, {}, {}};
        spec.groups.push_back({{reads[0], paired ? reads[1] : std::filesystem::path{}}});
        if (io != "pread" && io != "mmap" && io != "buffered") throw std::runtime_error("unknown IO backend");
        auto source = checked(fastqSourceBackend().open(spec));
        const auto pipeline_setup_seconds = elapsed(init_clock);
        const auto load_seconds = elapsed(loading);
        Totals totals;
        DiscardOutput sink;
        const auto started = Clock::now();
        const auto report = checked(runParallelAlignment(*source,sink,{},defaultStarSjOutputConfig(),*view.metadata,threads,1ULL<<20,
            [&]() -> Result<std::unique_ptr<StageWorkspace>> {
                auto workspace = std::make_unique<Workspace>(totals);
                workspace->seed = checked(finder->createWorkspace(limits,budget));
                workspace->window = checked(builder->createWorkspace(window_config,view,limits,budget));
                workspace->stitch = paired ? checked(pair->createWorkspace(pair_config,score,view,limits,budget)) :
                    checked(single->createWorkspace(single_config,score,view,limits,budget));
                return std::unique_ptr<StageWorkspace>(std::move(workspace));
            },
            [&](RawFragment&& raw, StageWorkspace& base, LegacyRandomState&) -> Result<FragmentEffects> {
                auto& workspace = static_cast<Workspace&>(base);
                auto clock = Clock::now();
                const auto process = [&](const auto& input) {
                    ++workspace.profile.fragments;
                    workspace.profile.seconds[0] += elapsed(clock);
                    clock = Clock::now();
                    checked(finder->find(input.view(),*workspace.seed,workspace.seeds));
                    workspace.profile.seconds[1] += elapsed(clock);
                    if (workspace.seeds.markers.normal_early_stop) return;
                    clock = Clock::now();
                    checked(builder->build(input.view(),workspace.seeds,view,window_config,*workspace.window,workspace.windows));
                    workspace.profile.seconds[2] += elapsed(clock);
                    if (workspace.windows.markers.normal_early_stop) return;
                    clock = Clock::now();
                    if constexpr (std::is_same_v<std::decay_t<decltype(input)>,SingleMappingRead>)
                        checked(single->stitchSingle(input,workspace.windows,view,single_config,score,*workspace.stitch,workspace.candidates));
                    else checked(pair->stitchPair(input,workspace.windows,view,pair_config,score,*workspace.stitch,workspace.candidates));
                    const auto stitch_seconds = elapsed(clock);
                    workspace.profile.seconds[3] += stitch_seconds;
                    workspace.profile.candidates += workspace.candidates.candidates.size();
                    if (stitch_seconds > workspace.profile.longest_stitch_seconds) {
                        workspace.profile.longest_stitch_seconds = stitch_seconds;
                        workspace.profile.longest_stitch_fragment = input.view().fragment.ordinal;
                        workspace.profile.longest_stitch_windows = workspace.windows.windows.size();
                        workspace.profile.longest_stitch_max_seeds = 0;
                        for (const auto& window : workspace.windows.windows)
                            workspace.profile.longest_stitch_max_seeds = std::max<std::uint64_t>(
                                workspace.profile.longest_stitch_max_seeds, window.seeds.size());
                    }
                };
                auto& first = *raw.mates[0];
                if (paired) {
                    auto& second = *raw.mates[1];
                    auto read = preparePairedFastq(std::move(first.header),std::move(first.sequence),std::move(*first.quality),
                        std::move(second.header),std::move(second.sequence),std::move(*second.quality),raw.id.ordinal);
                    process(read.mapping);
                } else {
                    auto read = prepareSingleFastq(std::move(first.header),std::move(first.sequence),std::move(*first.quality),raw.id.ordinal);
                    process(read.mapping);
                }
                FragmentEffects effects{};
                effects.fragment = effects.junctions.fragment = raw.id;
                return effects;
            }));
        const auto mapping_seconds = elapsed(started);
        std::ofstream out(output);
        out.precision(12);
        out << "{\n  \"scope\": \"diagnostic mapping stages; no selection/SAM; stage seconds sum over workers\",\n"
            << "  \"threads\": " << threads << ",\n  \"reads_or_pairs\": " << report.fragments
            << ",\n  \"candidate_count\": " << totals.candidates << ",\n  \"load_seconds\": " << load_seconds
            << ",\n  \"reference_seconds\": " << reference_seconds << ",\n  \"index_seconds\": " << index_seconds
            << ",\n  \"seed_bind_seconds\": " << seed_bind_seconds << ",\n  \"pipeline_setup_seconds\": " << pipeline_setup_seconds
            << ",\n  \"wall_seconds\": " << mapping_seconds << ",\n  \"prepare_seconds\": " << totals.seconds[0]
            << ",\n  \"seed_seconds\": " << totals.seconds[1] << ",\n  \"window_seconds\": " << totals.seconds[2]
            << ",\n  \"stitch_seconds\": " << totals.seconds[3]
            << ",\n  \"worker_order\": \"workspace destruction order, not stable thread IDs\",\n  \"workers\": [";
        for (std::size_t i = 0; i < totals.workers.size(); ++i) {
            const auto& worker = totals.workers[i];
            out << (i ? ",\n" : "\n") << "    {\"fragments\":" << worker.fragments
                << ",\"candidate_count\":" << worker.candidates
                << ",\"prepare_seconds\":" << worker.seconds[0] << ",\"seed_seconds\":" << worker.seconds[1]
                << ",\"window_seconds\":" << worker.seconds[2] << ",\"stitch_seconds\":" << worker.seconds[3]
                << ",\"longest_stitch_seconds\":" << worker.longest_stitch_seconds
                << ",\"longest_stitch_fragment_ordinal\":" << worker.longest_stitch_fragment
                << ",\"longest_stitch_windows\":" << worker.longest_stitch_windows
                << ",\"longest_stitch_max_seeds\":" << worker.longest_stitch_max_seeds << '}';
        }
        out << "\n  ]\n}\n";
        if (!out) throw std::runtime_error("cannot write profile");
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
