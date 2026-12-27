#pragma once

#include "backend.hpp"

namespace krinon::star2711b {

// Auxiliary structures such as LCP tables and Krinon's extended k-mer hash have their own
// artifacts. The core SA format stays stable across rebuilds.
struct IndexExtensionIdentity {
    std::string backend_id, format_id;
    std::uint32_t format_version;
    std::string artifact_sha256, core_index_sha256, reference_semantic_id,
                build_options_sha256;
};

class IIndexExtension {
public:
    virtual ~IIndexExtension() = default;
    virtual const IndexExtensionIdentity& identity() const noexcept = 0;
};
using IndexExtensionLease = std::shared_ptr<const IIndexExtension>;

struct IndexExtensionRequest {
    std::string backend_id;
    std::filesystem::path artifact;
    BackendOptions options;
};

class IIndexExtensionBackend {
public:
    virtual ~IIndexExtensionBackend() = default;
    virtual std::string_view backendId() const noexcept = 0;
    // The concrete extension can downcast a compatible core index and use its
    // native SA/prefix views. The common ISearchIndex remains format agnostic.
    virtual Result<IndexExtensionLease> build(const IndexExtensionRequest&,
        SearchIndexLease core, ReferenceLease reference) = 0;
    virtual Result<IndexExtensionLease> load(const IndexExtensionRequest&,
        SearchIndexLease core, ReferenceLease reference) = 0;
    virtual Status save(const IIndexExtension&, const std::filesystem::path&) = 0;
};

struct SearchIndexBundle {
    SearchIndexLease core;
    ReferenceLease reference;
    std::vector<IndexExtensionLease> extensions;
    IndexExtensionLease findExtension(std::string_view backend_id) const noexcept;
};

// Publish the bundle after verifying that every extension matches the core artifact and reference
// generation. This keeps LCP and hash tables consistent after annotation updates.
Result<SearchIndexBundle> bindIndexExtensions(SearchIndexLease core,
    ReferenceLease reference, std::span<const IndexExtensionLease> extensions);

} // namespace krinon::star2711b
