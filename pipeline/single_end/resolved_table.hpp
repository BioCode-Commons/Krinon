#pragma once
#include "../../reads/model.hpp"
#include <span>
#include <memory>
namespace krinon::star2711b::resolved_detail {
struct Key {std::span<const BaseCode> bases;std::uint64_t mismatch=0,hash=0;};
bool prepareKey(const MappingRead&,Key&)noexcept;
struct TableConfig {std::size_t shards=256,sets=4096,payload_bytes=440ULL<<20;std::uint64_t hash_mask=UINT64_MAX;};
struct TableEvent {std::uint64_t empty=0,expired=0,collision=0,replaced=0,wrap=0,duplicate=0,inserted=0;std::uint64_t wait_ns=0;};
class Table {
public:
 explicit Table(TableConfig={});~Table();
 std::size_t lookup(const Key&,std::span<std::byte>,TableEvent&,bool measure_wait=false)const;
 bool insert(const Key&,std::span<const std::byte>,TableEvent&,bool measure_wait=false)const;
 std::size_t allocatedBytes()const noexcept;
 double initializationSeconds()const noexcept;
private:struct Impl;std::unique_ptr<Impl> impl_;
};
}
