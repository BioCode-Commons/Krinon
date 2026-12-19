#pragma once

#include "umi.hpp"

#include <map>
#include <mutex>

namespace krinon::star2711b::solo {

struct MultiRead { std::uint32_t umi; int set; };

// Negative values below the two GeneAssignment sentinels are references
// to candidate sets. Repeated sets share storage across reads and cells.
class MultiGenes {
public:
    int intern(std::vector<std::uint32_t>);
    void distribute(Column&,std::vector<MultiRead>&,std::vector<std::uint32_t>& excluded,
                    const SoloOptions&) const;
private:
    using Candidates=std::vector<std::uint32_t>;
    struct Shard {
        std::mutex mutex;
        std::map<Candidates,int> sets;
        std::vector<const Candidates*> by_id;
    };
    static constexpr int shards=64;
    std::array<Shard,shards> data_;
    const Candidates& lookup(int set) const;
};

void writeDistributions(const std::filesystem::path&,const SoloOptions&,std::span<const Column>,
                        std::size_t genes,std::size_t barcodes,bool whitelist);

} // namespace krinon::star2711b::solo
