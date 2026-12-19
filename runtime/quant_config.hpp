#pragma once

#include "../solo/config.hpp"
#include "../quantification/transcript_options.hpp"

namespace krinon::star2711b {

void runCellFiltering(const std::filesystem::path&,const std::string&,const SoloOptions&);

struct QuantOptions {
    bool gene_counts = false;
    SoloOptions solo;
    TranscriptOptions transcripts;
    bool enabled() const { return gene_counts || solo.enabled || transcripts.write(); }
};

} // namespace krinon::star2711b
