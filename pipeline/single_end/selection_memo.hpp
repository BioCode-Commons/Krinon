#pragma once

#include "resolved_codec.hpp"
#include <algorithm>
#include <atomic>
#include <cstring>
#include <functional>
#include <memory>
#include <mutex>
#include <string_view>

namespace krinon::star2711b {

// One instance per fixed-configuration, deterministic FASTQ run. A tag is
// only a fast negative test. Verify the entire key under the shard lock.
class SelectionMemo {
    static constexpr std::size_t shards = 256;
    struct Slot {
        std::atomic<std::uint64_t> tag{0};
        std::uint64_t position = 0;
    };
    struct alignas(64) Shard {
        std::mutex mutex;
        std::uint64_t next = 1;
    };
    struct Record {
        std::uint64_t mismatch;
        std::uint32_t length;
        std::uint32_t size;
    };

    std::array<Shard, shards> stripes;
    const std::size_t mask, capacity;
    std::unique_ptr<Slot[]> slots;
    std::unique_ptr<std::byte[]> data;
public:
    struct Key {
        std::string_view sequence;
        std::uint64_t mismatch, hash;
    };
    static Key key(const MappingRead& read) {
        const auto& bases = read.encoded[0];
        const std::string_view sequence(reinterpret_cast<const char*>(bases.data()), bases.size());
        const auto mismatch = read.budget.mismatch_limit;
        return {sequence, mismatch, (std::hash<std::string_view>{}(sequence) ^
                (mismatch * 0x9e3779b97f4a7c15ULL)) | (1ULL << 63)};
    }

    explicit SelectionMemo(unsigned bits = 23, std::size_t bytes_per_shard = 8ULL << 20)
        : mask((std::size_t{1} << std::max(8u, bits)) - 1), capacity(bytes_per_shard),
          slots(std::make_unique<Slot[]>(mask + 1)),
          data(std::make_unique_for_overwrite<std::byte[]>(shards * capacity)) {}

    std::size_t lookup(const Key& k, resolved_detail::ValueBuffer& bytes) {
        const auto& slot = slots[k.hash & mask];
        if (slot.tag.load(std::memory_order_relaxed) != k.hash) return 0;
        const auto index = k.hash & (shards - 1);
        auto& shard = stripes[index];
        std::lock_guard lock(shard.mutex);
        if (slot.tag.load(std::memory_order_relaxed) != k.hash ||
            shard.next - slot.position > capacity) return 0;
        const auto* ptr = data.get() + index * capacity + slot.position % capacity;
        Record record;
        std::memcpy(&record, ptr, sizeof record);
        if (record.length != k.sequence.size() || record.mismatch != k.mismatch ||
            std::memcmp(ptr + sizeof record, k.sequence.data(), record.length)) return 0;
        std::memcpy(bytes.data(), ptr + sizeof record + record.length, record.size);
        return record.size;
    }

    void insert(const Key& k, std::span<const std::byte> value) {
        const auto size = sizeof(Record) + k.sequence.size() + value.size();
        if (size > capacity || value.empty() || value.size() > resolved_detail::max_value_bytes) return;
        const auto index = k.hash & (shards - 1);
        auto& shard = stripes[index];
        std::lock_guard lock(shard.mutex);
        // Logical positions include unused space at the end of each lap.
        // A live record therefore never straddles the end of the ring.
        auto offset = shard.next % capacity;
        if (offset + size > capacity) {
            shard.next += capacity - offset;
            offset = 0;
        }
        auto* ptr = data.get() + index * capacity + offset;
        const Record header{k.mismatch, std::uint32_t(k.sequence.size()), std::uint32_t(value.size())};
        std::memcpy(ptr, &header, sizeof header);
        std::memcpy(ptr + sizeof header, k.sequence.data(), k.sequence.size());
        std::memcpy(ptr + sizeof header + k.sequence.size(), value.data(), value.size());
        auto& slot = slots[k.hash & mask];
        slot.position = shard.next;
        shard.next += size;
        slot.tag.store(k.hash, std::memory_order_relaxed);
    }
};

} // namespace krinon::star2711b
