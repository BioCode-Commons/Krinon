#pragma once
#include "krinon_compact.hpp"
#include <cassert>
#include "krinon_state.hpp"
namespace krinon::star2711b {
Result<std::shared_ptr<const ISingleStitcher>> makeKrinonCompactDirectSingleStitcher(ReferenceLease);
namespace krinon_stitch {
// Read-only sizing fact from the retained legacy workspace. Never grow n merely
// because compact descriptors occupy less storage.
std::size_t legacySingleWorkspaceBytes(std::size_t n);
std::size_t compactDirectSingleWorkspaceBytes(std::size_t n);
std::optional<std::size_t> compactDirectBorrowedForOracle(const StageWorkspace&);
std::optional<std::array<std::uint64_t,4>> compactDirectReuseFactsForOracle(const StageWorkspace&);
std::optional<std::array<Score,2>> compactDirectMateScoresForOracle(const StageWorkspace&);
#ifndef NDEBUG
std::optional<std::array<std::uint64_t,4>> compactDirectExceptionFactsForOracle(const StageWorkspace&);
std::array<std::uint64_t,4> compactDirectExceptionSequenceForOracle(TransitionEngine&,const PathState&,std::uint32_t);
#endif
struct DirectStep {
    std::uint64_t descriptor=absent;
    bool inherited=false;
#ifndef NDEBUG
    std::uint64_t context=0;
#endif
};
struct DirectTransition {
    Segment last;
    Counts added;
    // former is a canonical HistoryPool ID, never a pointer or a copied Segment.
    std::uint64_t former=absent,prototype_length=0,read_end=0,genome_end=0;
    std::uint32_t target_seed=0;
    Score score=0;
};
class DirectTransitions {
    struct Coordinate {std::uint64_t read,genome;bool end;};
    WorkVector<DirectTransition> descriptors_;
#ifndef NDEBUG
    const HistoryPool* owner_=nullptr;
    std::uint64_t epoch_=0;
#endif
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
    void invalidateBorrowed() noexcept {
        descriptors_.clear();
#ifndef NDEBUG
        owner_=nullptr;epoch_=0;
#endif
    }
    void reset(){invalidateBorrowed();overflow_.clear();exons_=connectors_=0;}
#ifndef NDEBUG
    bool validOwnerForOracle(const HistoryPool& pool)const noexcept{return owner_==&pool&&epoch_==pool.epoch();}
#endif
    void preallocate(std::size_t edges,std::size_t seeds){limit_=edges;descriptors_.freeze(edges);overflow_.freeze(2*seeds);}
    static std::size_t bytes(std::size_t edges,std::size_t seeds){return edges*sizeof(DirectTransition)+2*seeds*sizeof(Coordinate);}
    void seed(const PathState& p){port(p.last.read,p.last.genome,false);port(p.read_end+1,p.genome_end+1,true);charge(false);}
    void chargeJoined(const PathState& a,const PathState& b){charge(a.blocks!=b.blocks);}
    DirectStep record(const PathState&,const PathState&,const HistoryPool&);
    DirectStep reuse(const PathState&,DirectStep);
    PathState apply(const PathState&,DirectStep,HistoryPool&)const;
    std::size_t stored()const noexcept{return descriptors_.size();}
    std::size_t logicalEdges()const noexcept{return exons_+connectors_;}
};
}
}
