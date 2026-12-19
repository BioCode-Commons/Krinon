#pragma once

#include "../quantification/transcript_index.hpp"

#include <mutex>

namespace krinon::star2711b::solo {

struct VelocityEntry {
    std::uint32_t gene;
    std::array<std::uint32_t,3> count{};
};
struct VelocityColumn {
    std::uint64_t cell;
    std::vector<VelocityEntry> entries;
};
struct VelocityRead { std::uint32_t umi, model; };

// Many reads support identical transcript sets. Keep one copy of each
// distinct set and store its ID with the ordinary barcode and molecule.
class Velocity {
    using Model=std::vector<VelocityMatch>;
    struct Hash {
        std::size_t operator()(const Model&) const;
    };
    struct Shard {
        std::mutex mutex;
        std::unordered_map<Model,std::uint32_t,Hash> ids;
        std::vector<const Model*> models;
    };
    static constexpr std::uint32_t shard_count=128;
    std::array<Shard,shard_count> shards_;
    const Model& get(std::uint32_t id) const;
public:
    std::uint32_t classify(const TranscriptIndex&,std::span<const SamRecord>,unsigned strand,bool projected_pair);
    VelocityColumn collapse(std::uint64_t cell,std::vector<VelocityRead>&,const TranscriptIndex&) const;
};

} // namespace krinon::star2711b::solo
