#include "sparse_uniqueness.hpp"
#include "krinon_extension.hpp"
#include "mapped_index_file.hpp"
#include "../common/sha256.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <span>
#include <stdexcept>
#include <string_view>

namespace krinon::star2711b {

void SparseUniqueness::load(const SuffixArrayIndex& index, const GenomeReferenceData& reference,
                            const KrinonSearchExtension& extension) {
    const auto* setting = std::getenv("KRINON_SPARSE_INDEX");
    if (setting && std::string_view(setting) == "0") return;
    const auto& id = index.identity();
    const auto& ext = extension.identity();
    // Dynamic junction insertion clears the original core identity. A new
    // reference or rebuilt suffix array must have its own optional table.
    if (id.artifact_sha256.size() != 64 || id.reference_semantic_id != reference.semanticId() ||
        id.artifact_sha256 != ext.core_index_sha256 || ext.reference_semantic_id != reference.semanticId() ||
        index.algorithmId() != "sais-v1" || index.suffixLengthMax() < 255 ||
        index.suffixArray().size() != extension.suffixCount()) return;
    const auto path = index.artifact().parent_path() / filename;
    const auto expected = header(id.artifact_sha256, id.reference_semantic_id,
                                 index.physicalLength(), index.suffixArray().size());
    const auto total = expected.size() + bytes(index.physicalLength()) + 64;
    std::error_code ec;
    if (std::filesystem::file_size(path, ec) != total || ec) return;
    try {
        auto file = MappedIndexFile::open(path, total);
        if (!file || std::memcmp(file->data, expected.data(), expected.size())) return;
        const auto digest = sha256(std::as_bytes(std::span(file->data, total - 64)));
        if (std::memcmp(file->data + total - 64, digest.data(), 64)) {
            std::fprintf(stderr, "sparse_uniqueness disabled: checksum mismatch\n");
            return;
        }
        file->ready(total);
        owner_ = std::move(file);
        bounds_ = owner_->data + expected.size();
        std::fprintf(stderr, "sparse_uniqueness stride=%u bytes=%zu\n", stride, owner_->size);
    } catch (const std::runtime_error& error) {
        std::fprintf(stderr, "sparse_uniqueness disabled: %s\n", error.what());
    }
}

} // namespace krinon::star2711b
