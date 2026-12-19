#pragma once

#include "../reference/view.hpp"
#include "../sam/model.hpp"
#include "../statistics/interface.hpp"

#include <array>
#include <filesystem>
#include <span>
#include <string_view>
#include <unordered_map>

namespace krinon::star2711b {

struct GeneInfo {
    std::string id, name, type;
};

struct GeneCandidates {
    unsigned strand;
    std::vector<std::uint32_t> ids;
};

struct GeneAssignment {
    static constexpr int missing=-1, ambiguous=-2;
    std::array<int,3> gene{missing,missing,missing};
    GeneCandidates* candidates=nullptr;
    void add(int id, unsigned strand, bool reverse);
};

// Unstranded, same-strand and opposite-strand overlap use the same exon
// lookup. Coalesce exons only within the same gene and annotated strand.
class GeneIndex {
public:
    enum class Mode { Exons, GeneSpans, Names };
    GeneIndex()=default;
    GeneIndex(const std::filesystem::path& directory, const ReferenceMetadata&, Mode mode=Mode::Exons);
    const std::vector<GeneInfo>& genes() const { return genes_; }
    GeneAssignment assign(std::span<const SamRecord> records,GeneCandidates* =nullptr) const;
    GeneAssignment containing(std::span<const SamRecord> records,GeneCandidates* =nullptr) const;
private:
    struct Interval {
        std::uint64_t start, end, max_end;
        int gene;
        unsigned strand;
    };
    void query(std::uint64_t start, std::uint64_t end, bool reverse, GeneAssignment&) const;
    std::vector<GeneInfo> genes_;
    std::unordered_map<std::string_view,std::uint64_t> chromosomes_;
    std::vector<Interval> intervals_;
    static constexpr unsigned bin_bits=14;
    std::vector<std::size_t> bins_;
};

class GeneCounts {
public:
    explicit GeneCounts(const GeneIndex&);
    void add(std::span<const SamRecord>);
    void write(const std::filesystem::path&, const StatsDelta&) const;
private:
    using Counts=std::array<std::uint64_t,3>;
    const GeneIndex& index_;
    std::vector<Counts> counts_;
    Counts ambiguous_{};
};

} // namespace krinon::star2711b
