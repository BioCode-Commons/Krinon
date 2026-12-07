#include "resolved_reuse.hpp"
#include "resolved_codec.hpp"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <mutex>
#include <stdexcept>
namespace krinon::star2711b {
namespace {
using Clock = std::chrono::steady_clock;
std::uint64_t ns(Clock::time_point t) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - t).count();
}
constexpr std::uint64_t admission_ns = 32000;
Failure error(FragmentId id, std::string m) {
    return {ErrorKind::Internal, Stage::Plan, id, 1, std::move(m)};
}

} // namespace
struct ResolvedReusePipeline::Impl {
    std::shared_ptr<const ISingleReadPipeline> inner;
    ReferenceLease reference;
    std::shared_ptr<const ISingleSamProjector> projector;
    SinglePipelineConfig config;
    ResolvedReuseConfig options;
    resolved_detail::Table table;
    mutable std::mutex mutex;
    mutable unsigned workers = 0;
    struct Workspace final : StageWorkspace {
        Impl &owner;
        std::unique_ptr<StageWorkspace> inner, sam;
        bool eligible;
        resolved_detail::ValueBuffer bytes;
        resolved_detail::Resolved restored;
        WorkspaceIdentity id{"resolved-result-reuse-v1", 1, "instance-owned"};
        Workspace(Impl &p, std::unique_ptr<StageWorkspace> i, std::unique_ptr<StageWorkspace> s,
                  bool e)
            : owner(p), inner(std::move(i)), sam(std::move(s)), eligible(e) {}
        ~Workspace() override {
            std::lock_guard lock(owner.mutex);
            --owner.workers;
        }
        const WorkspaceIdentity &identity() const noexcept override { return id; }
        void reset() noexcept override {
            inner->reset();
            if (sam)
                sam->reset();
        }
    };
    Impl(std::shared_ptr<const ISingleReadPipeline> i, ReferenceLease r,
         std::shared_ptr<const ISingleSamProjector> p, SinglePipelineConfig c,
         ResolvedReuseConfig o)
        : inner(std::move(i)), reference(std::move(r)), projector(std::move(p)),
          config(std::move(c)), options(std::move(o)), table(options.table) {
        if (!inner || !reference || !projector || options.mode == ResolvedReuseMode::Off)
            throw std::invalid_argument("invalid resolved wrapper binding");
        // Includes 128KiB/worker reserved for bounded decoded value, postprocessing
        // effects, a second small SAM workspace, RNG snapshot and allocator slack.
        if (table.allocatedBytes() + sizeof(Impl) + 32 * (sizeof(Workspace) + (128ULL << 10)) >
            512ULL * 1024 * 1024)
            throw std::runtime_error("resolved fixed 512MiB budget exceeded");
    }
    Result<FragmentEffects> compute(PreparedSingleRead &&read, Workspace &w,
                                    LegacyRandomState &random) const {
        resolved_detail::Key key;
        const bool eligible = w.eligible && resolved_detail::prepareKey(read.mapping.view(), key);
        std::size_t size = 0;
        if (eligible) {
            size = table.lookup(key, w.bytes);
        }
        if (size) {
            {
                auto &value = w.restored;
                if (!resolved_detail::decode(std::span(w.bytes).first(size), value) ||
                    value.candidates.generation.value != reference->view().generation.value)
                    return error(read.original.id, "resolved cache decode/reference failure");
                w.sam->reset();
                return finalizeSingle(read, value.candidates, value.selection, value.decision,
                                      reference->view(), config, *projector, *w.sam);
            }
        }
        // The only mandatory ordinary-mode clock: fixed fresh-cost admission.

        const auto t = Clock::now();
        auto result = inner->traceSingle(std::move(read), *w.inner, random);
        const auto fresh_ns = ns(t);
        if (auto *failure = std::get_if<Failure>(&result)) {
            return *failure;
        }
        auto &fresh = std::get<SingleReadComputation>(result);
        if (eligible && fresh_ns >= admission_ns) {
            const auto value =
                resolved_detail::encode(fresh.candidates, fresh.selection, fresh.filter, w.bytes);
            if (value.reason == resolved_detail::EncodeReason::Invalid)
                return error(fresh.read.original.id,
                             "resolved fresh value references inconsistent");
            if (value.reason == resolved_detail::EncodeReason::Success)
                table.insert(key, std::span(w.bytes).first(value.size));
        }
        return std::move(fresh.effects);
    }
};
ResolvedReusePipeline::ResolvedReusePipeline(std::shared_ptr<const ISingleReadPipeline> i,
                                             ReferenceLease r,
                                             std::shared_ptr<const ISingleSamProjector> p,
                                             SinglePipelineConfig c, ResolvedReuseConfig o)
    : impl_(std::make_unique<Impl>(std::move(i), std::move(r), std::move(p), std::move(c),
                                   std::move(o))) {}
ResolvedReusePipeline::~ResolvedReusePipeline() = default;
std::string_view ResolvedReusePipeline::backendId() const noexcept {
    return "resolved-result-reuse-v1";
}
Result<std::unique_ptr<StageWorkspace>>
ResolvedReusePipeline::createWorkspace(const WorkspaceBudget &b) const {
    auto &p = *impl_;
    auto inner = p.inner->createWorkspace(b);
    if (auto *e = std::get_if<Failure>(&inner))
        return *e;
    const bool eligible = b.scratch_bytes_max == UINT64_MAX && b.hit_page_size == 128;
    std::unique_ptr<StageWorkspace> sam;
    if (eligible) {
        auto got = p.projector->createWorkspace(p.config.sam, p.config.limits, b);
        if (auto *e = std::get_if<Failure>(&got))
            return *e;
        sam = std::get<std::unique_ptr<StageWorkspace>>(std::move(got));
    }
    std::lock_guard lock(p.mutex);
    if (p.workers >= 32)
        return Failure{ErrorKind::Capacity,
                       Stage::Plan,
                       {},
                       1,
                       "resolved wrapper supports at most 32 simultaneous workers"};
    auto out = std::make_unique<Impl::Workspace>(
        p, std::get<std::unique_ptr<StageWorkspace>>(std::move(inner)), std::move(sam), eligible);
    ++p.workers;
    return std::unique_ptr<StageWorkspace>(std::move(out));
}
Result<FragmentEffects> ResolvedReusePipeline::computeSingle(PreparedSingleRead &&r,
                                                             StageWorkspace &w,
                                                             LegacyRandomState &rng) const {
    auto &state = static_cast<Impl::Workspace &>(w);
    return impl_->compute(std::move(r), state, rng);
}
Result<SingleReadComputation> ResolvedReusePipeline::traceSingle(PreparedSingleRead &&r,
                                                                 StageWorkspace &w,
                                                                 LegacyRandomState &rng) const {
    return impl_->inner->traceSingle(std::move(r), *static_cast<Impl::Workspace &>(w).inner, rng);
}
ResolvedReuseMode resolvedReuseModeFromEnvironment() {
    const auto *x = std::getenv("KRINON_RESOLVED_REUSE");
    const std::string_view s = x ? x : "off";
    if (s == "off")
        return ResolvedReuseMode::Off;
    if (s == "on")
        return ResolvedReuseMode::On;
    throw std::runtime_error(
        "KRINON_RESOLVED_REUSE must be off or on; shadow instrumentation was removed");
}
Result<std::shared_ptr<const ISingleReadPipeline>>
bindResolvedReuse(std::shared_ptr<const ISingleReadPipeline> inner, ReferenceLease r,
                  std::shared_ptr<const ISingleSamProjector> p, const SinglePipelineConfig &c,
                  ResolvedReuseConfig options, bool audited) {
    if (options.mode == ResolvedReuseMode::Off)
        return inner;
    // The original admission proof depended on the withdrawn whole-read shortcut.
    // Keep the cache implementation for recovery, but never enable it by binding.
    std::clog << "resolved_reuse requested=on actual=off reason=withdrawn_full_unique_proof\n";
    return inner;
}
} // namespace krinon::star2711b
