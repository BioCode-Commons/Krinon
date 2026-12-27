#pragma once

#include <cstdint>
#include <string>
#include <vector>
#include "../common/types.hpp"
#include "../reference/view.hpp"

namespace krinon::star2711b {

// GTF models retain the original exon rows and IDs assigned in encounter order.
struct GeneModel {
    GeneId id; // Zero-based encounter ID. The legacy GTF-SJ writer adds one.
    std::string external_id, name, biotype;
};
struct ExonModel {
    TranscriptId transcript;
    GeneId gene;
    ChromosomeId chromosome;
    GenomeRange interval;
    std::uint64_t source_line, encounter_order;
};
struct TranscriptModel {
    TranscriptId id;
    std::string external_id;
    Strand strand; // The first encountered transcript strand, as in STAR.
    std::vector<std::uint64_t> exon_indices; // Overlapping exons keep separate entries.
};
struct AnnotationCatalog {
    std::vector<GeneModel> genes;
    std::vector<TranscriptModel> transcripts;
    std::vector<ExonModel> exons;
    std::vector<Diagnostic> diagnostics;
    bool active; // Active with a GTF path and positive overhang.
};
enum class JunctionOrigin { ExistingIndex, JunctionFile, Gtf };
struct JunctionProposal {
    ChromosomeId chromosome;
    GenomeRange intron;
    Strand strand;
    JunctionOrigin origin;
    std::uint8_t legacy_priority; // Existing index 30; GTF 20; junction file 10.
    std::uint64_t source_order;
    std::vector<GeneId> genes; // Sorted unique IDs for GTF-derived junction metadata.
};
struct PreparedJunctionDatabase {
    std::vector<SjdbEntry> entries;
    std::vector<std::uint64_t> winning_proposal_indices;
    std::uint64_t overhang;
    std::vector<Diagnostic> diagnostics;
};

} // namespace krinon::star2711b
