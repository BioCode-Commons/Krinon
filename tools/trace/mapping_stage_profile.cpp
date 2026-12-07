#include "../../runtime/mapping_backends.hpp"
#include "../../runtime/defaults.hpp"
#include "../../runtime/alignment_scheduler.hpp"
#include "../../reference/genome.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../seed_search/krinon_tail_search.hpp"
#include "../../seed_search/krinon_fmd_search.hpp"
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
    detail::TailSearchStatistics tail;
    detail::FmdSearchStatistics fmd;
    detail::FmdHybridStatistics hybrid;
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
        const auto* tail_setting=std::getenv("KRINON_TAIL_STATS");
        const bool tail_stats=tail_setting && std::string_view(tail_setting)=="1";
        const auto* fmd_setting=std::getenv("KRINON_FMD_STATS");
        const auto* probe_setting=std::getenv("KRINON_FMD_HYBRID_PROBE");
        const bool hybrid_probe=probe_setting && std::string_view(probe_setting)=="1";
        const bool fmd_stats=hybrid_probe || (fmd_setting && std::string_view(fmd_setting)=="1");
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
                    // Opt-in statistics use a separate compiled search specialization.
                    // Keep ordinary timing runs free of per-probe increments.
                    detail::tailSearchStatistics=tail_stats ? &workspace.profile.tail : nullptr;
                    detail::fmdSearchStatistics=fmd_stats ? &workspace.profile.fmd : nullptr;
                    detail::fmdHybridStatistics=hybrid_probe ? &workspace.profile.hybrid : nullptr;
                    detail::fmdProbeFragment=input.view().fragment.ordinal;detail::fmdProbeCall=0;
                    const auto found=finder->find(input.view(),*workspace.seed,workspace.seeds);
                    detail::tailSearchStatistics=nullptr;
                    detail::fmdSearchStatistics=nullptr;
                    detail::fmdHybridStatistics=nullptr;
                    checked(found);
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
                << ",\"tail_calls\":" << worker.tail.calls << ",\"tail_key_queries\":" << worker.tail.key_queries
                << ",\"tail_key_lookups\":" << worker.tail.key_lookups << ",\"tail_legacy_fallbacks\":" << worker.tail.legacy_fallbacks
                << ",\"tail_unique_verified\":" << worker.tail.unique_verified << ",\"tail_unique_proven\":" << worker.tail.unique_proven
                << ",\"tail_collision_fallbacks\":" << worker.tail.collision_fallbacks
                << ",\"tail_prefix_skipped_characters\":" << worker.tail.prefix_skipped_characters
                << ",\"tail_fully_certified_queries\":" << worker.tail.fully_certified_queries
                << ",\"tail_reference_verifications\":" << worker.tail.reference_verifications
                << ",\"fmd_calls\":" << worker.fmd.calls
                << ",\"fmd_rank_pairs\":" << worker.fmd.rank_pairs
                << ",\"fmd_same_block\":" << worker.fmd.same_block
                << ",\"fmd_singletons\":" << worker.fmd.singletons
                << ",\"fmd_byte_characters\":" << worker.fmd.byte_characters
                << ",\"fmd_short_prefix_queries\":" << worker.fmd.short_prefix_queries
                << ",\"fmd_lcp_checks\":" << worker.fmd.lcp_checks
                << ",\"fmd_singleton_bin0\":" << worker.fmd.singleton_lengths[0]
                << ",\"fmd_singleton_bin1\":" << worker.fmd.singleton_lengths[1]
                << ",\"fmd_singleton_bin2\":" << worker.fmd.singleton_lengths[2]
                << ",\"fmd_singleton_bin3\":" << worker.fmd.singleton_lengths[3]
                << ",\"fmd_singleton_bin4\":" << worker.fmd.singleton_lengths[4]
                << ",\"fmd_singleton_bin5\":" << worker.fmd.singleton_lengths[5]
                << ",\"fmd_singleton_bin6\":" << worker.fmd.singleton_lengths[6]
                << ",\"fmd_singleton_bin7\":" << worker.fmd.singleton_lengths[7]
                << ",\"jump_attempts\":" << worker.fmd.jump.attempts
                << ",\"jump_successes\":" << worker.fmd.jump.successes
                << ",\"jump_fallbacks\":" << worker.fmd.jump.fallbacks
                << ",\"jump_forward_singletons\":" << worker.fmd.jump.forward_singletons
                << ",\"jump_wide_singletons\":" << worker.fmd.jump.wide_singletons
                << ",\"jump_lazy_reverse\":" << worker.fmd.jump.lazy_reverse
                << ",\"jump_corrections\":" << worker.fmd.jump.corrections
                << ",\"jump_boundary_steps\":" << worker.fmd.jump.boundary_steps
                << ",\"jump_key_probes0\":" << worker.fmd.jump.key_probes[0]
                << ",\"jump_key_probes1\":" << worker.fmd.jump.key_probes[1]
                << ",\"jump_sa_probes0\":" << worker.fmd.jump.sa_probes[0]
                << ",\"jump_sa_probes1\":" << worker.fmd.jump.sa_probes[1]
                << ",\"jump_characters0\":" << worker.fmd.jump.characters[0]
                << ",\"jump_characters1\":" << worker.fmd.jump.characters[1]
                << ",\"jump_cert0\":" << worker.fmd.jump.certificates[0]
                << ",\"jump_cert1\":" << worker.fmd.jump.certificates[1]
                << ",\"jump_cert2\":" << worker.fmd.jump.certificates[2]
                << ",\"jump_cert3\":" << worker.fmd.jump.certificates[3]
                << ",\"jump_cert4\":" << worker.fmd.jump.certificates[4]
                << ",\"jump_cert5\":" << worker.fmd.jump.certificates[5]
                << ",\"jump_cert6\":" << worker.fmd.jump.certificates[6]
                << ",\"jump_cert7\":" << worker.fmd.jump.certificates[7]
                << ",\"jump_cert8\":" << worker.fmd.jump.certificates[8]
                << ",\"forward_attempts\":" << worker.fmd.forward.attempts
                << ",\"forward_raw_absent_terminations\":" << worker.fmd.forward.raw_absent_terminations
                << ",\"forward_collision_empty_fallbacks\":" << worker.fmd.forward.collision_empty_fallbacks
                << ",\"forward_exact_wide\":" << worker.fmd.forward.exact_wide
                << ",\"forward_forward_singletons\":" << worker.fmd.forward.forward_singletons
                << ",\"forward_wide_singletons\":" << worker.fmd.forward.wide_singletons
                << ",\"forward_immediate_sa\":" << worker.fmd.forward.immediate_sa
                << ",\"forward_lazy_reverse\":" << worker.fmd.forward.lazy_reverse
                << ",\"forward_neighbor_sa_probes\":" << worker.fmd.forward.neighbor_sa_probes
                << ",\"forward_neighbor_characters\":" << worker.fmd.forward.neighbor_characters
                << ",\"forward_short_key_intervals\":" << worker.fmd.forward.short_key_intervals
                << ",\"forward_corrections\":" << worker.fmd.forward.corrections
                << ",\"forward_boundary_steps\":" << worker.fmd.forward.boundary_steps
                << ",\"forward_key_probes0\":" << worker.fmd.forward.key_probes[0]
                << ",\"forward_key_probes1\":" << worker.fmd.forward.key_probes[1]
                << ",\"forward_raw_absent0\":" << worker.fmd.forward.raw_absent[0]
                << ",\"forward_raw_absent1\":" << worker.fmd.forward.raw_absent[1]
                << ",\"forward_raw_singletons0\":" << worker.fmd.forward.raw_singletons[0]
                << ",\"forward_raw_singletons1\":" << worker.fmd.forward.raw_singletons[1]
                << ",\"forward_raw_multiple0\":" << worker.fmd.forward.raw_multiple[0]
                << ",\"forward_raw_multiple1\":" << worker.fmd.forward.raw_multiple[1]
                << ",\"forward_validation_sa_probes0\":" << worker.fmd.forward.validation_sa_probes[0]
                << ",\"forward_validation_sa_probes1\":" << worker.fmd.forward.validation_sa_probes[1]
                << ",\"forward_validation_characters0\":" << worker.fmd.forward.validation_characters[0]
                << ",\"forward_validation_characters1\":" << worker.fmd.forward.validation_characters[1]
                << ",\"forward_cert0\":" << worker.fmd.forward.certificates[0]
                << ",\"forward_cert1\":" << worker.fmd.forward.certificates[1]
                << ",\"forward_cert2\":" << worker.fmd.forward.certificates[2]
                << ",\"forward_cert3\":" << worker.fmd.forward.certificates[3]
                << ",\"forward_cert4\":" << worker.fmd.forward.certificates[4]
                << ",\"forward_cert5\":" << worker.fmd.forward.certificates[5]
                << ",\"forward_cert6\":" << worker.fmd.forward.certificates[6]
                << ",\"forward_cert7\":" << worker.fmd.forward.certificates[7]
                << ",\"forward_cert8\":" << worker.fmd.forward.certificates[8]
                << ",\"sa_calls\":" << worker.fmd.sa.calls
                << ",\"sa_probes\":" << worker.fmd.sa.probes
                << ",\"sa_characters\":" << worker.fmd.sa.characters
                << ",\"sa_cache_hits\":" << worker.fmd.sa.cache_hits
                << ",\"sa_boundary_steps\":" << worker.fmd.sa.boundary_steps
                << ",\"sa_endpoint_full\":" << worker.fmd.sa.endpoint_full
                << ",\"sa_endpoint_outside\":" << worker.fmd.sa.endpoint_outside
                << ",\"handoff_group0\":" << worker.fmd.handoffs[0]
                << ",\"handoff_group1\":" << worker.fmd.handoffs[1]
                << ",\"handoff_group2\":" << worker.fmd.handoffs[2]
                << ",\"candidate_count\":" << worker.candidates
                << ",\"prepare_seconds\":" << worker.seconds[0] << ",\"seed_seconds\":" << worker.seconds[1]
                << ",\"window_seconds\":" << worker.seconds[2] << ",\"stitch_seconds\":" << worker.seconds[3]
                << ",\"longest_stitch_seconds\":" << worker.longest_stitch_seconds
                << ",\"longest_stitch_fragment_ordinal\":" << worker.longest_stitch_fragment
                << ",\"longest_stitch_windows\":" << worker.longest_stitch_windows
                << ",\"longest_stitch_max_seeds\":" << worker.longest_stitch_max_seeds << '}';
        }
        out << "\n  ],\n  \"hybrid_probe\": {\"enabled\":" << (hybrid_probe?"true":"false") << ",\"rank_strata\":[";
        for(unsigned bin=0;bin<240;++bin){std::uint64_t total=0;for(const auto& w:totals.workers)total+=w.hybrid.rank_strata[bin];out<<(bin?",":"")<<total;}
        out << "],\"groups\":[";
        for(unsigned group=0;group<3;++group){detail::FmdCandidateStatistics c;
            for(const auto& w:totals.workers){const auto& v=w.hybrid.candidates[group];
                c.opportunities+=v.opportunities;c.rank_tail+=v.rank_tail;c.next_step_failure+=v.next_step_failure;
                c.shadow_calls+=v.shadow_calls;c.shadow_rank_tail+=v.shadow_rank_tail;c.shadow_mismatches+=v.shadow_mismatches;
                for(unsigned b=0;b<8;++b)c.rank_tail_bins[b]+=v.rank_tail_bins[b];
                for(unsigned b=0;b<64;++b)c.final_length_count[b]+=v.final_length_count[b];
                c.helper.calls+=v.helper.calls;c.helper.probes+=v.helper.probes;c.helper.characters+=v.helper.characters;
                c.helper.cache_hits+=v.helper.cache_hits;c.helper.boundary_steps+=v.helper.boundary_steps;
                c.helper.endpoint_full+=v.helper.endpoint_full;c.helper.endpoint_outside+=v.helper.endpoint_outside;
            }
            out<<(group?",":"")<<"{\"opportunities\":"<<c.opportunities<<",\"rank_tail\":"<<c.rank_tail
               <<",\"next_step_failure\":"<<c.next_step_failure<<",\"shadow_calls\":"<<c.shadow_calls
               <<",\"shadow_rank_tail\":"<<c.shadow_rank_tail<<",\"shadow_mismatches\":"<<c.shadow_mismatches
               <<",\"sa_probes\":"<<c.helper.probes<<",\"sa_characters\":"<<c.helper.characters
               <<",\"sa_boundary_steps\":"<<c.helper.boundary_steps<<",\"sa_cache_hits\":"<<c.helper.cache_hits
               <<",\"endpoint_full\":"<<c.helper.endpoint_full<<",\"endpoint_outside\":"<<c.helper.endpoint_outside<<",\"rank_tail_bins\":[";
            for(unsigned b=0;b<8;++b)out<<(b?",":"")<<c.rank_tail_bins[b];out<<"],\"final_length_count\":[";
            for(unsigned b=0;b<64;++b)out<<(b?",":"")<<c.final_length_count[b];out<<"]}";
        }
        out << "]}\n}\n";
        if (!out) throw std::runtime_error("cannot write profile");
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
