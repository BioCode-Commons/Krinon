#pragma once
#include "../../seed_search/interleaved_delivery.hpp"
#include "mapping_interface.hpp"
namespace krinon::star2711b {
struct InterleavedCandidateLane {
    InterleavedFrame frame;
    std::unique_ptr<InterleavedSeedSession> search;
    SeedBatch seeds;
    const void *mapper = nullptr;
    const SingleMappingRead *read = nullptr;
    StageWorkspace *shared = nullptr;
    ~InterleavedCandidateLane() { clear(); }
    void clear() noexcept {
        if (search)
            search->cancel();
        read = nullptr;
        shared = nullptr;
        mapper = nullptr;
    }
};
// Optional per-read start/finish only. Probe advances call the concrete native
// session directly, never this virtual interface.
class InterleavedCandidateMapper : public ISingleCandidateMapper {
  public:
    virtual bool interleavedMetadataBounded() const noexcept { return false; }
    virtual Result<std::unique_ptr<InterleavedCandidateLane>>
    createLane(StageWorkspace &) const = 0;
    virtual Status startLane(const SingleMappingRead &, StageWorkspace &,
                             InterleavedCandidateLane &) const = 0;
    virtual Status finishLane(StageWorkspace &, InterleavedCandidateLane &,
                              CandidateSet &) const = 0;
};
} // namespace krinon::star2711b
