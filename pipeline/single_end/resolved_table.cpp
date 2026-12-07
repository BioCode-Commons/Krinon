#include "resolved_table.hpp"
#include "resolved_codec.hpp"
#include <cstring>
#include <mutex>
#include <stdexcept>
#include <sys/mman.h>
namespace krinon::star2711b::resolved_detail {
namespace {
struct Slot {
    std::uint64_t hash = 0, ticket = 0;
};
static_assert(sizeof(Slot) == 16);
struct Header {
    std::uint64_t ticket;
    std::uint32_t total, value;
    std::uint64_t mismatch;
    std::uint16_t length, reserved;
    std::uint32_t version;
};
static_assert(sizeof(Header) == 32);
struct alignas(64) Shard {
    std::mutex lock;
    std::uint64_t next = 8;
    bool disabled = false;
};
bool power(std::size_t n) { return n && !(n & (n - 1)); }
} // namespace
bool prepareKey(const MappingRead &r, Key &key) noexcept {
    const auto L = r.budget.legacy_Lread;
    if (!L || L > 255 || r.mates.size() != 1 || r.revert_strand ||
        r.budget.legacy_original_pair_length != L || r.budget.biological_bases != L ||
        r.budget.mismatch_limit > L)
        return false;
    const auto &m = r.mates[0];
    const auto &c = m.clipping;
    if (m.original_length != L || m.clipped_length != L || m.reverse_complemented_in_combined ||
        m.combined_forward_interval.begin.value || m.combined_forward_interval.end.value != L ||
        c.fixed_5p || c.fixed_3p || c.adapter_5p || c.adapter_3p || c.after_adapter_5p ||
        c.after_adapter_3p || c.total_5p || c.total_3p)
        return false;
    for (const auto &s : r.encoded)
        if (s.size() != L)
            return false;
    std::uint64_t h = 14695981039346656037ULL;
    auto byte = [&](unsigned x) {
        h ^= x;
        h *= 1099511628211ULL;
    };
    byte(L);
    for (unsigned i = 0; i < 8; ++i)
        byte((r.budget.mismatch_limit >> (8 * i)) & 255);
    for (auto x : r.encoded[0]) {
        if (static_cast<unsigned>(x) > 3)
            return false;
        byte(static_cast<unsigned>(x));
    }
    h ^= h >> 32;
    h *= 0xd6e8feb86659fd93ULL;
    h ^= h >> 32;
    key = {r.encoded[0], r.budget.mismatch_limit, h};
    return true;
}
struct Table::Impl {
    TableConfig config;
    std::size_t directory_bytes, per_shard, total_bytes;
    Slot *directory = nullptr;
    std::byte *payload = nullptr;
    std::unique_ptr<Shard[]> shards;
    explicit Impl(TableConfig c) : config(c) {
        if (!power(c.shards) || c.shards > 256 || !power(c.sets) || c.sets > 4096 ||
            c.payload_bytes > 440ULL * 1024 * 1024 || c.payload_bytes % c.shards)
            throw std::invalid_argument("invalid resolved table bounds");
        per_shard = c.payload_bytes / c.shards;
        if (per_shard < 64 || per_shard % 8)
            throw std::invalid_argument("invalid resolved ring size");
        directory_bytes = c.shards * c.sets * 4 * sizeof(Slot);
        total_bytes = directory_bytes + c.payload_bytes;
        void *p =
            mmap(nullptr, total_bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (p == MAP_FAILED)
            throw std::bad_alloc();
        directory = static_cast<Slot *>(p);
        payload = reinterpret_cast<std::byte *>(p) + directory_bytes;
        try {
            shards = std::make_unique<Shard[]>(c.shards);
        } catch (...) {
            munmap(p, total_bytes);
            throw;
        }
        std::memset(p, 0, total_bytes);
    }
    ~Impl() {
        if (directory)
            munmap(directory, total_bytes);
    }
    bool valid(const Shard &s, std::uint64_t ticket, Header &h) const {
        if (!ticket || ticket >= s.next || ticket < (s.next > per_shard ? s.next - per_shard : 0))
            return false;
        const auto offset = ticket % per_shard;
        if (offset > per_shard - sizeof(Header))
            return false;
        const auto shard = &s - shards.get();
        std::memcpy(&h, payload + shard * per_shard + offset, sizeof h);
        return h.ticket == ticket && h.version == 1 && h.length && h.length <= 255 && h.value &&
               h.value <= max_value_bytes && h.total >= sizeof(Header) + h.length + h.value &&
               h.total % 8 == 0 && h.total <= per_shard - offset && h.total <= s.next - ticket;
    }
    bool equal(const Key &k, std::size_t shard, std::uint64_t ticket, const Header &h) const {
        return h.length == k.bases.size() && h.mismatch == k.mismatch &&
               !std::memcmp(payload + shard * per_shard + ticket % per_shard + sizeof(Header),
                            k.bases.data(), h.length);
    }
};
Table::Table(TableConfig c) : impl_(std::make_unique<Impl>(c)) {}
Table::~Table() = default;
std::size_t Table::allocatedBytes() const noexcept {
    return impl_->total_bytes + sizeof(Impl) + impl_->config.shards * sizeof(Shard);
}
std::size_t Table::lookup(const Key &k, std::span<std::byte> out) const {
    auto &p = *impl_;
    const auto hash = k.hash, si = hash & (p.config.shards - 1),
               set = (hash / p.config.shards) & (p.config.sets - 1);
    auto &shard = p.shards[si];
    std::unique_lock lock(shard.lock);
    if (shard.disabled)
        return 0;
    for (unsigned i = 0; i < 4; ++i) {
        const auto &slot = p.directory[(si * p.config.sets + set) * 4 + i];
        if (!slot.ticket) {
            continue;
        }
        Header h{};
        if (!p.valid(shard, slot.ticket, h)) {
            continue;
        }
        if (slot.hash != hash)
            continue;
        if (!p.equal(k, si, slot.ticket, h)) {
            continue;
        }
        if (h.value > out.size())
            throw std::runtime_error("resolved lookup scratch too small");
        std::memcpy(out.data(),
                    p.payload + si * p.per_shard + slot.ticket % p.per_shard + sizeof(Header) +
                        h.length,
                    h.value);
        return h.value;
    }
    return 0;
}
bool Table::insert(const Key &k, std::span<const std::byte> value) const {
    auto &p = *impl_;
    if (k.bases.empty() || k.bases.size() > 255 || value.empty() || value.size() > max_value_bytes)
        return false;
    const auto total = (sizeof(Header) + k.bases.size() + value.size() + 7) & ~std::size_t(7);
    if (total > p.per_shard)
        return false;
    const auto hash = k.hash, si = hash & (p.config.shards - 1),
               set = (hash / p.config.shards) & (p.config.sets - 1);
    auto &shard = p.shards[si];
    std::unique_lock lock(shard.lock);
    if (shard.disabled)
        return false;
    auto *slots = p.directory + (si * p.config.sets + set) * 4;
    Slot *chosen = nullptr;
    bool unused = false;
    for (unsigned i = 0; i < 4; ++i) {
        Header h{};
        const bool live = p.valid(shard, slots[i].ticket, h);
        if (live && slots[i].hash == hash && p.equal(k, si, slots[i].ticket, h)) {
            return true;
        }
        if (!live) {
            if (!unused) {
                chosen = slots + i;
                unused = true;
            }
        } else if (!unused && (!chosen || slots[i].ticket < chosen->ticket))
            chosen = slots + i;
    }
    // No wrapping of logical tickets: permanently disable this shard at exhaustion.
    if (shard.next > UINT64_MAX - 2 * p.per_shard) {
        shard.disabled = true;
        return false;
    }
    auto offset = shard.next % p.per_shard;
    if (total > p.per_shard - offset) {
        shard.next += p.per_shard - offset;
        offset = 0;
    }
    const auto ticket = shard.next;
    Header h{ticket,
             static_cast<std::uint32_t>(total),
             static_cast<std::uint32_t>(value.size()),
             k.mismatch,
             static_cast<std::uint16_t>(k.bases.size()),
             0,
             1};
    auto *dst = p.payload + si * p.per_shard + offset;
    std::memcpy(dst, &h, sizeof h);
    std::memcpy(dst + sizeof h, k.bases.data(), k.bases.size());
    std::memcpy(dst + sizeof h + k.bases.size(), value.data(), value.size());
    shard.next += total;
    *chosen = Slot{hash, ticket};
    return true;
}
} // namespace krinon::star2711b::resolved_detail
