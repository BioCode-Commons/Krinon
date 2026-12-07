#pragma once
#include "mapping_interface.hpp"
#include <array>
#include <iosfwd>
#include <span>
namespace krinon::star2711b {
enum class CandidateReuseMode { Off, On };
struct CandidateReuseConfig {
    CandidateReuseMode mode = CandidateReuseMode::Off;
    std::size_t slots = 1U << 20; // Bounded table capacity.
};
namespace reuse_detail {
constexpr std::size_t payload_bytes = 2032;
using Bytes = std::array<std::byte, payload_bytes>;
std::size_t encodeKey(const MappingRead &, std::span<std::byte>);
std::size_t encodeCandidates(const CandidateSet &, std::span<std::byte>);
bool decodeCandidates(std::span<const std::byte>, CandidateSet &);
} // namespace reuse_detail
class CandidateReuseMapper final : public ISingleCandidateMapper {
  public:
    CandidateReuseMapper(std::shared_ptr<const ISingleCandidateMapper>, CandidateReuseConfig);
    ~CandidateReuseMapper() override;
    std::string_view backendId() const noexcept override;
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget &) const override;
    Status mapSingle(const SingleMappingRead &, StageWorkspace &, CandidateSet &) const override;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
CandidateReuseMode candidateReuseModeFromEnvironment();
// Checks actual search implementation and explicit audited runtime configuration before allocation.
Result<std::shared_ptr<const ISingleCandidateMapper>>
bindCandidateReuse(std::shared_ptr<const ISingleCandidateMapper>, const ISeedFinder &,
                   std::string_view window_backend, std::string_view stitch_backend,
                   bool stage_profile, CandidateReuseMode);
} // namespace krinon::star2711b
