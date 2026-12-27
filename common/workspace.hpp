#pragma once

#include <cstdint>
#include <string>
#include <string_view>
#include "types.hpp"

namespace krinon::star2711b {

// Workspace identity includes backend layout and the bound reference/configuration.
struct WorkspaceIdentity {
    std::string backend_id;
    std::uint32_t layout_version;
    std::string binding_fingerprint;
};
struct WorkspaceBudget {
    std::uint64_t scratch_bytes_max;
    std::uint64_t hit_page_size;
};
class StageWorkspace {
public:
    // Each workspace belongs to the kernel and configuration that created it. The caller maintains
    // this pairing across reads. identity() exposes the binding for diagnostics.
    virtual ~StageWorkspace() = default;
    virtual const WorkspaceIdentity& identity() const noexcept = 0;
    virtual void reset() noexcept = 0;
};
class IStageKernel {
public:
    virtual ~IStageKernel() = default;
    virtual std::string_view backendId() const noexcept = 0;
    // Each stage declares its own factory inputs.
};

} // namespace krinon::star2711b
