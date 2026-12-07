#pragma once
#include "../../reads/model.hpp"
#include <memory>
#include <span>
namespace krinon::star2711b::resolved_detail {
struct Key {
    std::span<const BaseCode> bases;
    std::uint64_t mismatch = 0, hash = 0;
};
bool prepareKey(const MappingRead &, Key &) noexcept;
struct TableConfig {
    std::size_t shards = 256, sets = 4096, payload_bytes = 440ULL << 20;
};
class Table {
  public:
    explicit Table(TableConfig = {});
    ~Table();
    std::size_t lookup(const Key &, std::span<std::byte>) const;
    bool insert(const Key &, std::span<const std::byte>) const;
    std::size_t allocatedBytes() const noexcept;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
} // namespace krinon::star2711b::resolved_detail
