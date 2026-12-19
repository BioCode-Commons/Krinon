#pragma once

#include "model.hpp"
#include "../reference/genome.hpp"

#include <filesystem>

namespace krinon::star2711b {
struct ReferenceTransform {
    unsigned copies=0;
    std::filesystem::path vcf;
    bool transcriptome=false;
    bool enabled() const { return transcriptome || copies; }
};

std::shared_ptr<const GenomeStorage> transformReference(const GenomeStorage&, AnnotationCatalog&,
    const ReferenceTransform&, const std::filesystem::path& output);
} // namespace krinon::star2711b
