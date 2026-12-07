#include "candidate_reuse.hpp"
#include "../../seed_search/sa_delivery.hpp"
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <stdexcept>
#include <sys/mman.h>
namespace krinon::star2711b {
namespace {
constexpr unsigned lock_count = 4096;
struct alignas(64) Slot {
    std::uint64_t hash;
    std::uint16_t key_size, value_size;
    std::uint32_t reserved;
    reuse_detail::Bytes payload;
};
static_assert(sizeof(Slot) == 2048);
std::uint64_t hashKey(std::span<const std::byte> b) {
    std::uint64_t h = 14695981039346656037ULL;
    for (auto c : b) {
        h ^= std::to_integer<unsigned char>(c);
        h *= 1099511628211ULL;
    }
    h ^= h >> 32;
    h *= 0xd6e8feb86659fd93ULL;
    h ^= h >> 32;
    return h;
}
Failure error(std::string m, std::optional<FragmentId> f = {}) {
    return {ErrorKind::Internal, Stage::Stitch, f, 1, std::move(m)};
}

} // namespace
struct CandidateReuseMapper::Impl {
    std::shared_ptr<const ISingleCandidateMapper> inner;
    CandidateReuseConfig config;
    Slot *slots = nullptr;
    std::size_t groups, bytes;
    std::unique_ptr<std::uint8_t[]> next;
    mutable std::array<std::mutex, lock_count> locks;
    mutable std::mutex owner_mutex;
    mutable bool budget_bound = false;
    mutable WorkspaceBudget budget{};
    mutable unsigned workspaces = 0;

    struct Workspace final : StageWorkspace {
        Impl &owner;
        std::unique_ptr<StageWorkspace> inner;
        bool eligible;
        reuse_detail::Bytes key, value;
        WorkspaceIdentity id{"exact-candidate-reuse-v1", 1, "instance-owned"};
        Workspace(Impl &o, std::unique_ptr<StageWorkspace> w, bool e)
            : owner(o), inner(std::move(w)), eligible(e) {}
        ~Workspace() override {
            std::lock_guard lock(owner.owner_mutex);
            --owner.workspaces;
        }
        const WorkspaceIdentity &identity() const noexcept override { return id; }
        void reset() noexcept override { inner->reset(); }
    };
    Impl(std::shared_ptr<const ISingleCandidateMapper> m, CandidateReuseConfig c)
        : inner(std::move(m)), config(std::move(c)), groups(config.slots / 4),
          bytes(config.slots * sizeof(Slot)) {
        if (!inner || config.mode == CandidateReuseMode::Off || config.slots < 4 ||
            config.slots > (1U << 20) || (config.slots & (config.slots - 1)))
            throw std::invalid_argument("invalid bounded candidate reuse configuration");
        next = std::make_unique<std::uint8_t[]>(groups);
        void *memory =
            mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (memory == MAP_FAILED)
            throw std::bad_alloc();
        slots = static_cast<Slot *>(memory);
        std::memset(slots, 0, bytes);
        // Bound all fixed metadata and worst supported 256 worker buffers below 2.2e9.
        if (bytes + groups + sizeof(Impl) + 256 * sizeof(Workspace) > 2'200'000'000ULL)
            throw std::runtime_error("candidate table accounting exceeds fixed budget");
    }
    ~Impl() {
        if (slots)
            munmap(slots, bytes);
    }
    Status map(const SingleMappingRead &read, Workspace &w, CandidateSet &out) const {
        const auto key_size = w.eligible ? reuse_detail::encodeKey(read.view(), w.key) : 0;
        const auto hash = key_size ? (hashKey(std::span(w.key).first(key_size))) : 0;

        std::size_t value_size = 0;
        const auto group = hash & (groups - 1);
        if (key_size) {

            {
                std::unique_lock lock(locks[group % lock_count]);
                for (unsigned i = 0; i < 4; ++i) {
                    const auto &slot = slots[4 * group + i];
                    if (!slot.key_size) {
                        continue;
                    }
                    if (slot.hash == hash) {
                        if (slot.key_size == key_size &&
                            !std::memcmp(slot.payload.data(), w.key.data(), key_size)) {
                            value_size = slot.value_size;
                            std::memcpy(w.value.data(), slot.payload.data() + key_size, value_size);
                            break;
                        }
                    }
                }
            }
        }

        if (value_size) {
            const bool decoded =
                reuse_detail::decodeCandidates(std::span(w.value).first(value_size), out);

            if (!decoded)
                return error("candidate cache decode failed", read.view().fragment);
            return std::monostate{};
        }

        auto status = inner->mapSingle(read, *w.inner, out);

        if (std::holds_alternative<Failure>(status))
            return status;
        if (!out.markers.diagnostics.empty()) {
            return status;
        }
        if (!key_size) {
            return status;
        }

        value_size = reuse_detail::encodeCandidates(
            out, std::span(w.value).first(reuse_detail::payload_bytes - key_size));
        if (!value_size) {
            return status;
        }

        {
            std::unique_lock lock(locks[group % lock_count]);
            Slot *target = nullptr;
            bool existing = false;
            for (unsigned i = 0; i < 4; ++i) {
                auto &slot = slots[4 * group + i];
                if (!slot.key_size && !target)
                    target = &slot;
                if (slot.key_size == key_size && slot.hash == hash &&
                    !std::memcmp(slot.payload.data(), w.key.data(), key_size)) {
                    existing = true;
                    break;
                }
            }
            if (!existing) {
                if (!target) {
                    target = &slots[4 * group + next[group]];
                    next[group] = (next[group] + 1) % 4;
                }
                target->hash = hash;
                target->key_size = key_size;
                target->value_size = value_size;
                std::memcpy(target->payload.data(), w.key.data(), key_size);
                std::memcpy(target->payload.data() + key_size, w.value.data(), value_size);
            }
        }

        return status;
    }
};
CandidateReuseMapper::CandidateReuseMapper(std::shared_ptr<const ISingleCandidateMapper> m,
                                           CandidateReuseConfig c)
    : impl_(std::make_unique<Impl>(std::move(m), std::move(c))) {}
CandidateReuseMapper::~CandidateReuseMapper() = default;
std::string_view CandidateReuseMapper::backendId() const noexcept {
    return "exact-candidate-reuse-v1";
}
Result<std::unique_ptr<StageWorkspace>>
CandidateReuseMapper::createWorkspace(const WorkspaceBudget &budget) const {
    auto inner = impl_->inner->createWorkspace(budget);
    if (auto *f = std::get_if<Failure>(&inner))
        return *f;
    std::lock_guard lock(impl_->owner_mutex);
    if (impl_->workspaces >= 256)
        return Failure{ErrorKind::Capacity,
                       Stage::Plan,
                       {},
                       1,
                       "candidate reuse supports at most 256 active workspaces"};
    if (!impl_->budget_bound) {
        impl_->budget = budget;
        impl_->budget_bound = true;
    }
    const bool eligible = budget.scratch_bytes_max == impl_->budget.scratch_bytes_max &&
                          budget.hit_page_size == impl_->budget.hit_page_size;
    auto result = std::make_unique<Impl::Workspace>(
        *impl_, std::get<std::unique_ptr<StageWorkspace>>(std::move(inner)), eligible);
    ++impl_->workspaces;
    return std::unique_ptr<StageWorkspace>(std::move(result));
}
Status CandidateReuseMapper::mapSingle(const SingleMappingRead &r, StageWorkspace &w,
                                       CandidateSet &out) const {
    auto *actual = dynamic_cast<Impl::Workspace *>(&w);
    if (!actual || &actual->owner != impl_.get())
        return error("candidate reuse workspace belongs to a different binding", r.view().fragment);
    return impl_->map(r, *actual, out);
}
CandidateReuseMode candidateReuseModeFromEnvironment() {
    const char *setting = std::getenv("KRINON_CANDIDATE_REUSE");
    const std::string_view value = setting ? setting : "off";
    if (value == "off")
        return CandidateReuseMode::Off;
    if (value == "on")
        return CandidateReuseMode::On;
    throw std::invalid_argument(
        "KRINON_CANDIDATE_REUSE must be off or on; shadow instrumentation was removed");
}
Result<std::shared_ptr<const ISingleCandidateMapper>>
bindCandidateReuse(std::shared_ptr<const ISingleCandidateMapper> mapper, const ISeedFinder &finder,
                   std::string_view window, std::string_view stitch, bool profile,
                   CandidateReuseMode mode) {
    if (mode == CandidateReuseMode::Off)
        return mapper;
    const auto setting = [](const char *key, const char *wanted) {
        const auto *value = std::getenv(key);
        return value && std::string_view(value) == wanted;
    };
    if (!setting("KRINON_INDEX_ANON_HUGE", "1") || std::getenv("LD_PRELOAD") || profile ||
        window != "krinon" || stitch != "krinon" || !isPacked3SuffixSeedFinder(finder) ||
        !setting("KRINON_SEED_LOOKUP", "legacy") || !setting("KRINON_SEED_GENOME", "packed3") ||
        !setting("KRINON_PACKED_PACKER", "bmi2") || !setting("KRINON_WINDOW_IMPL", "legacy") ||
        !setting("KRINON_MATCH_RUN", "scalar") || !setting("KRINON_SPLICE_SCAN", "avx2"))
        return Failure{ErrorKind::Config,
                       Stage::Plan,
                       {},
                       1,
                       "candidate reuse requires actual packed3 and explicit audited native SE "
                       "configuration; stage profiler bypass is unsupported"};
    return std::shared_ptr<const ISingleCandidateMapper>(std::make_shared<CandidateReuseMapper>(
        std::move(mapper), CandidateReuseConfig{mode, 1U << 20}));
}
} // namespace krinon::star2711b
