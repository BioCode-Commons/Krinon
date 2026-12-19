#pragma once

#include "junction.hpp"
#include "../sam/attributes.hpp"
#include "../sam/single_projector.hpp"
#include "../sam/paired_projector.hpp"

#include <fstream>
#include <mutex>

namespace krinon::star2711b::chimeric {

// Reuse the original read and its worker's SAM projector for the two
// segments. The ordinary projection and its candidate set remain intact.
struct RecordInput {
    const PreparedSingleRead* single;
    const PreparedReadPair* pair;
    const ISingleSamProjector* se;
    const IPairedSamProjector* pe;
    StageWorkspace& workspace;
    std::array<std::uint64_t,2> starts{};
};

class Records {
public:
    Records(const Config&,ReferenceView,const SamAttributes&,SamConfig,const std::string& prefix);
    void header(std::span<const std::byte>);
    void write(const Search&,const RecordInput&,std::span<const Junction>,const Junction& best,
               ProjectedOutput&,bool merged);
    void finish();
private:
    std::vector<SamRecord> project(const RecordInput&,const CandidateSet&,int representative,
                                   bool primary,unsigned hit,unsigned count,bool bam) const;
    Config config_;
    ReferenceView reference_;
    SamAttributes attributes_;
    SamConfig sam_;
    std::optional<AttributeWriter> sam_tags_,bam_tags_;
    SamAttributes bam_attributes_;
    std::ofstream file_;
    std::mutex mutex_;
};

CandidateSet segments(const Search&,const Junction&,const RecordInput&,bool merged);

} // namespace krinon::star2711b::chimeric
