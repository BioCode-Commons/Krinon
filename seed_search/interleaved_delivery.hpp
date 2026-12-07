#pragma once
#include "interleaved_search.hpp"
namespace krinon::star2711b {
// Bound once per lane to the existing finder's resources. Destruction cancels
// the coroutine before releasing its immutable source lease.
class InterleavedSeedSession {
  public:
    struct Impl;
    explicit InterleavedSeedSession(std::unique_ptr<Impl>);
    ~InterleavedSeedSession();
    InterleavedSeedSession(const InterleavedSeedSession &) = delete;
    InterleavedSeedSession &operator=(const InterleavedSeedSession &) = delete;
    Status start(InterleavedFrame &, const MappingRead &, SeedBatch &);
    bool advance();
    Status finish(SeedBatch &);
    void cancel() noexcept;

  private:
    std::unique_ptr<Impl> impl_;
};
// Controlled-object layout accounting: native source, session, session implementation.
std::array<std::size_t, 3> interleavedSeedObjectSizes() noexcept;
Result<std::unique_ptr<InterleavedSeedSession>> makeInterleavedSeedSession(const ISeedFinder &,
                                                                           StageWorkspace &);
} // namespace krinon::star2711b
