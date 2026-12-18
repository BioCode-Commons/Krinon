#include "mapping_interface.hpp"

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <utility>

namespace krinon::star2711b {
namespace {

Failure mappingError(ErrorKind kind, std::string message,
                     std::optional<FragmentId> fragment = {}) {
    return Failure{kind, Stage::Plan, fragment, 1, std::move(message)};
}

using Clock = std::chrono::steady_clock;

bool pairedTimingEnabled() {
    static const bool enabled = [] {
        const char* value = std::getenv("KRINON_PE_STAGE_TIMING");
        return value && value[0] == '1' && value[1] == '\0';
    }();
    return enabled;
}

struct PairedTimingTotals {
    std::atomic<std::uint64_t> seed_ns{0}, window_ns{0}, stitch_ns{0}, calls{0};
    ~PairedTimingTotals() {
        std::cerr << "paired_mapping_stage_seconds seed=" << seed_ns.load() / 1e9
                  << " window=" << window_ns.load() / 1e9
                  << " stitch=" << stitch_ns.load() / 1e9
                  << " seed_calls=" << calls.load() << '\n';
    }
};

PairedTimingTotals& pairedTimingTotals() {
    static PairedTimingTotals totals;
    return totals;
}

class PairedMapperWorkspace final : public StageWorkspace {
public:
    PairedMapperWorkspace(std::string semantic_id,
                          std::unique_ptr<StageWorkspace> seed,
                          std::unique_ptr<StageWorkspace> window,
                          std::unique_ptr<StageWorkspace> stitch)
        : identity_{"star-2.7.11b-paired-candidate-v1", 1,
                    std::move(semantic_id)},
          seed(std::move(seed)), window(std::move(window)),
          stitch(std::move(stitch)), timing_enabled(pairedTimingEnabled()) {
        if (timing_enabled) (void)pairedTimingTotals();
    }
    ~PairedMapperWorkspace() override {
        if (!timing_enabled) return;
        auto& totals = pairedTimingTotals();
        totals.seed_ns.fetch_add(stage_ns[0], std::memory_order_relaxed);
        totals.window_ns.fetch_add(stage_ns[1], std::memory_order_relaxed);
        totals.stitch_ns.fetch_add(stage_ns[2], std::memory_order_relaxed);
        totals.calls.fetch_add(calls, std::memory_order_relaxed);
    }
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override {
        seed->reset();
        window->reset();
        stitch->reset();
    }
    std::unique_ptr<StageWorkspace> seed, window, stitch;
    SeedBatch seeds;
    WindowBatch windows;
    bool timing_enabled = false;
    std::uint64_t stage_ns[3]{};
    std::uint64_t calls = 0;
    template<bool timed, class Operation>
    Status runStage(unsigned stage, Operation&& operation) {
        if constexpr (timed) {
            const auto started = Clock::now();
            auto status = operation();
            stage_ns[stage] += std::chrono::duration_cast<std::chrono::nanoseconds>(
                Clock::now() - started).count();
            return status;
        } else {
            return operation();
        }
    }
private:
    WorkspaceIdentity identity_;
};

class PairedCandidateMapper final : public IPairedCandidateMapper {
public:
    PairedCandidateMapper(ReferenceLease reference,
        std::shared_ptr<const ISeedFinder> seed,
        std::shared_ptr<const IWindowBuilder> window,
        std::shared_ptr<const IPairedStitcher> stitch,
        PairedCandidateMappingConfig config)
        : reference_(std::move(reference)), seed_(std::move(seed)),
          window_(std::move(window)), stitch_(std::move(stitch)),
          config_(std::move(config)),
          semantic_id_(reference_->view().semantic_id) {
#ifndef KRINON_KEEP_PAIRED_SEED_STREAM
        reduce_seeds_ = window_->backendId() == "krinon-window-v1" &&
            config_.window.winAnchorMultimapNmax > 0;
#endif
    }

    std::string_view backendId() const noexcept override {
        return "star-2.7.11b-paired-candidate-v1";
    }

    Result<std::unique_ptr<StageWorkspace>> createWorkspace(
        const WorkspaceBudget& budget) const override {
        const auto view = reference_->view();
        auto seed = seed_->createWorkspace(config_.limits, budget);
        if (std::holds_alternative<Failure>(seed))
            return std::get<Failure>(std::move(seed));
        auto window = window_->createWorkspace(
            config_.window, view, config_.limits, budget);
        if (std::holds_alternative<Failure>(window))
            return std::get<Failure>(std::move(window));
        auto stitch = stitch_->createWorkspace(
            config_.stitch, config_.score, view, config_.limits, budget);
        if (std::holds_alternative<Failure>(stitch))
            return std::get<Failure>(std::move(stitch));
        return std::unique_ptr<StageWorkspace>(std::make_unique<PairedMapperWorkspace>(
            semantic_id_, std::get<std::unique_ptr<StageWorkspace>>(std::move(seed)),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(window)),
            std::get<std::unique_ptr<StageWorkspace>>(std::move(stitch))));
    }

    Status mapPair(const PairedMappingRead& typed, StageWorkspace& workspace,
                   CandidateSet& out) const override {
        auto* stages = static_cast<PairedMapperWorkspace*>(&workspace);
        return stages->timing_enabled ? mapImpl<true>(typed, stages, out) :
                                        mapImpl<false>(typed, stages, out);
    }
private:
    template<bool timed>
    Status mapImpl(const PairedMappingRead& typed, PairedMapperWorkspace* stages,
                   CandidateSet& out) const {
        const auto& read = typed.view();
        stages->reset();
        if constexpr (timed) ++stages->calls;
        auto& seeds = stages->seeds;
        if (auto status = stages->runStage<timed>(0, [&] {
                return reduce_seeds_ ? seed_->findForPairedWindows(
                    read, *stages->seed, seeds, config_.window.winBinNbits) :
                    seed_->find(read, *stages->seed, seeds);
            });
            std::holds_alternative<Failure>(status)) return status;
        if (seeds.markers.normal_early_stop) {
            out = CandidateSet{};
            out.generation = reference_->view().generation;
            out.markers = seeds.markers;
            return std::monostate{};
        }
        auto& windows = stages->windows;
        const auto view = reference_->view();
        if (auto status = stages->runStage<timed>(1, [&] { return window_->build(
                read, seeds, view, config_.window, *stages->window, windows); });
            std::holds_alternative<Failure>(status)) return status;
        if (windows.markers.normal_early_stop) {
            out = CandidateSet{};
            out.generation = view.generation;
            out.markers = windows.markers;
            return std::monostate{};
        }
        return stages->runStage<timed>(2, [&] { return stitch_->stitchPair(
            typed, windows, view, config_.stitch, config_.score, *stages->stitch, out); });
    }
    ReferenceLease reference_;
    std::shared_ptr<const ISeedFinder> seed_;
    std::shared_ptr<const IWindowBuilder> window_;
    std::shared_ptr<const IPairedStitcher> stitch_;
    PairedCandidateMappingConfig config_;
    std::string semantic_id_;
    bool reduce_seeds_ = false;
};

} // namespace

Result<std::shared_ptr<const IPairedCandidateMapper>> composePairedCandidateMapper(
    ReferenceLease reference, std::shared_ptr<const ISeedFinder> seed,
    std::shared_ptr<const IWindowBuilder> window,
    std::shared_ptr<const IPairedStitcher> stitch,
    const PairedCandidateMappingConfig& config) {
    if (!reference || !seed || !window || !stitch)
        return mappingError(ErrorKind::Config, "paired candidate mapper needs all kernels");
    if (auto status = window->validateSeedContract(seed->outputContract(), config.window);
        std::holds_alternative<Failure>(status))
        return std::get<Failure>(std::move(status));
    return std::shared_ptr<const IPairedCandidateMapper>(
        std::make_shared<PairedCandidateMapper>(std::move(reference),
            std::move(seed), std::move(window), std::move(stitch), config));
}

} // namespace krinon::star2711b
