#pragma once

#include "gene_counts.hpp"

namespace krinon::star2711b {

struct TranscriptInfo {
    std::string name;
    std::uint64_t start, end, max_end;
    std::uint32_t strand, count, first, gene, length;
};

// Coordinates are half-open genomic intervals. The offsets count exonic
// bases from the left, regardless of the transcript strand.
struct TranscriptMatch {
    const TranscriptInfo* transcript;
    std::array<std::uint32_t,2> begin, end;
};

struct TranscriptEnds {
    struct Hit { std::uint32_t transcript,distance; };
    unsigned strand;
    std::vector<Hit> hits;
};

struct VelocityMatch {
    enum : std::uint8_t { Exonic=1, Intronic=2, Mixed=4, Spanning=8 };
    std::uint32_t transcript;
    std::uint8_t evidence;
    bool operator==(const VelocityMatch&) const=default;
};

class TranscriptIndex {
public:
    TranscriptIndex(const std::filesystem::path&,const ReferenceMetadata&,std::size_t gene_count);
    GeneAssignment assign(std::span<const SamRecord>) const;
    void velocity(std::span<const SamRecord>,unsigned strand,bool projected_pair,std::vector<VelocityMatch>&) const;
    int exonPriority(std::span<const SamRecord>,unsigned strand,GeneCandidates* =nullptr,
                     unsigned* priority=nullptr) const;
    GeneAssignment scan(std::span<const SamRecord>,std::vector<TranscriptMatch>* matches,GeneCandidates* =nullptr,
                        TranscriptEnds* ends=nullptr) const;
    const std::vector<TranscriptInfo>& entries() const { return transcripts_; }
private:
    struct Exon { std::uint32_t start, end, offset; };
    bool locate(const TranscriptInfo&,const SamRecord&,std::uint64_t start,
                std::uint32_t& left,std::uint32_t& right) const;
    std::vector<TranscriptInfo> transcripts_;
    std::vector<Exon> exons_;
    std::unordered_map<std::string_view,std::uint64_t> chromosomes_;
};

} // namespace krinon::star2711b
