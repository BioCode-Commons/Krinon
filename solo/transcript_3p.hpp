#pragma once

#include "partition.hpp"
#include "../quantification/transcript_index.hpp"

namespace krinon::star2711b::solo {

class Transcript3p {
    struct Observation {
        std::uint64_t molecule,read;
        std::uint32_t transcript,distance;
    };
    std::vector<std::uint32_t> clusters_;
    std::array<Partition<Observation>,partitionCount> groups_;
    std::array<std::uint64_t,10000> histogram_{};
public:
    Transcript3p(const std::filesystem::path&,const Barcodes&);
    int observe(const TranscriptIndex&,const Match&,std::uint64_t ordinal,
                std::span<const SamRecord>,unsigned strand);
    void write(const std::filesystem::path&,const SoloOptions&,const TranscriptIndex&,
               const GeneIndex&);
};

} // namespace krinon::star2711b::solo
