#pragma once
#include "krinon_stitch.hpp"
#include "krinon_state.hpp"
namespace krinon::star2711b {
Result<std::shared_ptr<const ISingleStitcher>> makeKrinonCompactSingleStitcher(ReferenceLease);
namespace krinon_stitch {
// Read-only sizing fact from the retained legacy workspace. Never grow n merely
// because compact descriptors occupy less storage.
std::size_t legacySingleWorkspaceBytes(std::size_t n);
std::size_t compactSingleWorkspaceBytes(std::size_t n);
std::optional<std::array<std::uint64_t,4>> compactReuseFactsForOracle(const StageWorkspace&);
std::optional<std::array<Score,2>> compactMateScoresForOracle(const StageWorkspace&);
struct CompactStep {
    std::uint64_t descriptor=absent;
    bool inherited=false;
#ifndef NDEBUG
    std::uint64_t context=0;
#endif
};
struct CompactTransition {
    Segment last;
    Counts added;
    std::uint64_t former=absent,prototype_length=0,read_end=0,genome_end=0;
    std::uint32_t target_seed=0;
    Score score=0;
};
class CompactTransitions {
    struct Coordinate {std::uint64_t read,genome;bool end;};
    WorkVector<CompactTransition> descriptors_;
    WorkVector<Segment> former_;
    WorkVector<Coordinate> overflow_;
    std::size_t limit_=SIZE_MAX,exons_=0,connectors_=0;
    void port(std::uint64_t read,std::uint64_t genome,bool end){
        if(read<1024&&genome<(1ULL<<52))return;
        for(const auto& c:overflow_)if(c.read==read&&c.genome==genome&&c.end==end)return;
        overflow_.push_back({read,genome,end});
    }
    void charge(bool opens){
        // Match legacy connector-before-exon exhaustion; no state is dropped.
        if(opens){if(connectors_==limit_)throw WorkspaceCapacity{};++connectors_;}
        if(exons_==limit_)throw WorkspaceCapacity{};++exons_;
    }
public:
    void reset(){descriptors_.clear();former_.clear();overflow_.clear();exons_=connectors_=0;}
    void preallocate(std::size_t edges,std::size_t seeds){limit_=edges;descriptors_.freeze(edges);former_.freeze(edges);overflow_.freeze(2*seeds);}
    static std::size_t bytes(std::size_t edges,std::size_t seeds){return edges*(sizeof(CompactTransition)+sizeof(Segment))+2*seeds*sizeof(Coordinate);}
    void seed(const PathState& p){port(p.last.read,p.last.genome,false);port(p.read_end+1,p.genome_end+1,true);charge(false);}
    void chargeJoined(const PathState& a,const PathState& b){charge(a.blocks!=b.blocks);}
    CompactStep record(const PathState&,const PathState&,const HistoryPool&);
    CompactStep reuse(const PathState&,CompactStep);
    PathState apply(const PathState&,CompactStep,HistoryPool&)const;
    std::size_t stored()const noexcept{return descriptors_.size();}
    std::size_t closed()const noexcept{return former_.size();}
    std::size_t logicalEdges()const noexcept{return exons_+connectors_;}
};
}
}
