#pragma once

#include "../single_end/mapping_interface.hpp"

namespace krinon::star2711b {

// STAR's Junctions format for a merged read describes the single read
// before mate projection. Observe the same window stream as the projector.
class ChimericCandidates final : public ISingleCandidateMapper {
public:
    explicit ChimericCandidates(const ISingleCandidateMapper& mapper) : mapper_(mapper) {}
    std::string_view backendId() const noexcept override { return mapper_.backendId(); }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& b) const override {
        return mapper_.createWorkspace(b);
    }
    Status mapSingle(const SingleMappingRead& read,StageWorkspace& workspace,CandidateSet& out) const override {
        auto result=mapper_.mapSingle(read,workspace,out);
        if (std::holds_alternative<Failure>(result)) return result;
        if (!out.windows.empty()) {
            merged=read.view();
            candidates=out;
        }
        return result;
    }
    Status mapSingleTo(const SingleMappingRead& read,StageWorkspace& workspace,
                       ISingleWindowSink& target,bool& mapped) const override {
        struct Capture final : ISingleWindowSink {
            ISingleWindowSink& projection;
            CandidateSet& set;
            Capture(ISingleWindowSink& p,CandidateSet& s) : projection(p),set(s) {}
            void accept(const AlignmentCandidate& c,std::size_t index,std::size_t count) override {
                projection.accept(c,index,count);
                if (!index) {
                    set.windows.push_back({c.window,{}});
                    set.windows.back().ordered.reserve(count);
                }
                const CandidateId id{set.candidates.size()};
                if (!index && (!set.best || c.metrics.score>set.candidates[set.best->value].metrics.score))
                    set.best=id;
                set.candidates.push_back(c);
                set.candidates.back().id=id;
                set.windows.back().ordered.push_back(id);
            }
        } capture(target,candidates);
        auto result=mapper_.mapSingleTo(read,workspace,capture,mapped);
        if (mapped && candidates.candidates.size()>=2) merged=read.view();
        return result;
    }
    mutable MappingRead merged{};
    mutable CandidateSet candidates{};
private:
    const ISingleCandidateMapper& mapper_;
};

} // namespace krinon::star2711b
