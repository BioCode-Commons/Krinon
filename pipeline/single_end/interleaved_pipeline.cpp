#include "interleaved_pipeline.hpp"
#include "../../seed_search/interleaved_diagnostic.hpp"
#include "interleaved_mapper.hpp"
#include "../../selection/star_select.hpp"
#include "../../reads/fastq_prepare.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <optional>
namespace krinon::star2711b {
namespace {
constexpr std::size_t effects_limit=65536;
Failure error(std::string text,std::optional<FragmentId> id={}){return {ErrorKind::Internal,Stage::Finish,id,1,std::move(text)};}
struct Lane {
    std::unique_ptr<InterleavedCandidateLane> candidate;
    std::optional<PreparedSingleRead> read;
    std::size_t position=0;
    bool occupied=false;
    ~Lane(){if(candidate)clear();}
    void clear()noexcept{candidate->clear();read.reset();occupied=false;}
};
struct Ready {std::size_t position=0;std::optional<FragmentEffects> effects;};
struct BatchStorage {std::array<Lane,4> lanes;std::array<Ready,16> ready;};
class Workspace final:public StageWorkspace {
    WorkspaceIdentity identity_{"interleaved-se-4-v1",1,"single"};
public:
    std::unique_ptr<StageWorkspace> mapper,sam;
    std::unique_ptr<BatchStorage> batch;
    Workspace(std::unique_ptr<StageWorkspace> m,std::unique_ptr<StageWorkspace> s):mapper(std::move(m)),sam(std::move(s)){}
    const WorkspaceIdentity& identity()const noexcept override{return identity_;}
    void reset()noexcept override{mapper->reset();sam->reset();}
};
bool supported(const SinglePipelineConfig& c){
    const auto& s=c.select;const auto& f=c.filter;const auto& a=c.sam;const auto& j=c.sj;
    return fullUniqueStitchLimitsSupported(c.stitch,c.limits)&&s.outFilterMultimapScoreRange==1&&s.outFilterMultimapNmax==10&&!s.outSAMmultNmax&&s.outMultimapperOrder=="Old_2.4"&&s.outSAMprimaryFlag=="OneBestScore"&&
        f.outFilterScoreMin==0&&f.outFilterScoreMinOverLread==.66&&f.outFilterMatchNmin==0&&f.outFilterMismatchNmax==10&&f.outFilterMatchNminOverLread==.66&&f.outFilterMismatchNoverLmax==.3&&f.outFilterMismatchNoverReadLmax==1.0&&
        a.enabled&&a.outSAMmode=="Full"&&(a.outSAMorder.empty()||a.outSAMorder=="Paired")&&a.outSAMreadID.empty()&&a.outSAMattributes==std::vector<std::string>{"Standard"}&&a.outSAMattrIHstart==1&&a.outSAMmapqUnique==255&&a.outSAMflagOR==0&&a.outSAMflagAND==65535&&a.unmapped_within&&!a.unmapped_fastx&&a.read_group_lines.empty()&&a.read_group_by_file.empty()&&a.limitOutSAMoneReadBytes==0&&a.header_hd.empty()&&a.header_pg.empty()&&a.command_line_full.empty()&&a.command_line_user.empty()&&a.header_extra.empty()&&a.extra_reference_lines.empty()&&a.header_comments.empty()&&
        j.enabled&&!j.unique_reads_only&&j.outSJfilterOverhangMin==std::array<std::int32_t,4>{30,12,12,12}&&j.outSJfilterCountUniqueMin==std::array<std::int32_t,4>{3,1,1,1}&&j.outSJfilterCountTotalMin==std::array<std::int32_t,4>{3,1,1,1}&&j.outSJfilterDistToOtherSJmin==std::array<std::int32_t,4>{10,0,5,10}&&j.outSJfilterIntronMaxVsReadN==std::vector<std::int32_t>{50000,100000,200000}&&j.limitOutSJoneRead==1000&&j.limitOutSJcollapsed==1000000;
}
bool bounded(const RawFragment& raw){
    if(raw.layout!=Layout::SE||raw.format!=FastxFormat::Fastq||!raw.mates[0]||raw.mates[1])return false;
    const auto& m=*raw.mates[0];
    return m.quality&&m.sequence.size()<=255&&m.sequence.capacity()<=512&&m.quality->size()==m.sequence.size()&&m.quality->capacity()<=512&&m.header.size()<=1024&&m.header.capacity()<=2048&&m.header_extra.empty()&&m.header_extra.capacity()<=15;
}
PreparedSingleRead prepare(RawFragment& raw){auto& m=*raw.mates[0];return prepareSingleFastq(std::move(m.header),std::move(m.sequence),std::move(*m.quality),raw.id.ordinal);}
class Pipeline final:public ISingleReadPipeline,public IInterleavedSinglePipeline {
    ReferenceLease reference_;SingleKernelBundle bundle_;SinglePipelineConfig config_;
    const InterleavedCandidateMapper* interleaved_;
    InterleavedSchedule schedule_;
public:
    Pipeline(ReferenceLease r,SingleKernelBundle b,SinglePipelineConfig c,InterleavedSchedule policy):reference_(std::move(r)),bundle_(std::move(b)),config_(std::move(c)),interleaved_(dynamic_cast<const InterleavedCandidateMapper*>(bundle_.mapper.get())),schedule_(policy){}
    std::string_view backendId()const noexcept override{return "interleaved-se-4-v1";}
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(const WorkspaceBudget& budget)const override{
        auto mapper=bundle_.mapper->createWorkspace(budget);if(auto* f=std::get_if<Failure>(&mapper))return *f;
        auto sam=bundle_.sam->createWorkspace(config_.sam,config_.limits,budget);if(auto* f=std::get_if<Failure>(&sam))return *f;
        auto w=std::make_unique<Workspace>(std::get<std::unique_ptr<StageWorkspace>>(std::move(mapper)),std::get<std::unique_ptr<StageWorkspace>>(std::move(sam)));
        if(budget.scratch_bytes_max==UINT64_MAX&&budget.hit_page_size==128){
            w->batch=std::make_unique<BatchStorage>();
            for(auto& lane:w->batch->lanes){auto c=interleaved_->createLane(*w->mapper);if(auto* f=std::get_if<Failure>(&c))return *f;lane.candidate=std::get<std::unique_ptr<InterleavedCandidateLane>>(std::move(c));}
        }
        return std::unique_ptr<StageWorkspace>(std::move(w));
    }
    Result<FragmentEffects> finish(const PreparedSingleRead& read,const CandidateSet& candidates,Workspace& w,LegacyRandomState& rng)const{
        SelectionResult selected{};auto status=bundle_.selection->select(read.mapping.view(),candidates,config_.select,rng,selected);if(auto* f=std::get_if<Failure>(&status))return *f;
        auto filtered=filterRead(read.mapping.view(),candidates,selected,config_.filter);if(auto* f=std::get_if<Failure>(&filtered))return *f;
        w.sam->reset();return finalizeSingle(read,candidates,selected,std::get<FilterDecision>(filtered),reference_->view(),config_,*bundle_.sam,*w.sam);
    }
    Result<SingleReadComputation> traceSingle(PreparedSingleRead&& read,StageWorkspace& base,LegacyRandomState& rng)const override{
        auto& w=static_cast<Workspace&>(base);w.reset();CandidateSet candidates{};auto status=bundle_.mapper->mapSingle(read.mapping,*w.mapper,candidates);if(auto* f=std::get_if<Failure>(&status))return *f;
        SelectionResult selected{};status=bundle_.selection->select(read.mapping.view(),candidates,config_.select,rng,selected);if(auto* f=std::get_if<Failure>(&status))return *f;
        auto filtered=filterRead(read.mapping.view(),candidates,selected,config_.filter);if(auto* f=std::get_if<Failure>(&filtered))return *f;const auto decision=std::get<FilterDecision>(filtered);
        auto effects=finalizeSingle(read,candidates,selected,decision,reference_->view(),config_,*bundle_.sam,*w.sam);if(auto* f=std::get_if<Failure>(&effects))return *f;
        return SingleReadComputation{std::move(read),std::move(candidates),std::move(selected),decision,std::get<FragmentEffects>(std::move(effects))};
    }
    Result<FragmentEffects> computeSingle(PreparedSingleRead&& read,StageWorkspace& w,LegacyRandomState& rng)const override{
        auto r=traceSingle(std::move(read),w,rng);if(auto* f=std::get_if<Failure>(&r))return *f;return std::move(std::get<SingleReadComputation>(r).effects);
    }
    Status computeBatch(ReadBatch& input,StageWorkspace& base,LegacyRandomState& rng,
        void* context,OrderedEffects emit,const std::atomic<bool>& cancelled,
        InterleavedBatchAudit* audit)const override {
        if(schedule_==InterleavedSchedule::StageV1)
            return computeBatchStageV1(input,base,rng,context,emit,cancelled,audit);
        return computeBatchProgressV2(input,base,rng,context,emit,cancelled,audit);
    }
    Status computeBatchStageV1(ReadBatch& input,StageWorkspace& base,LegacyRandomState& rng,
        void* context,OrderedEffects emit,const std::atomic<bool>& cancelled,
        InterleavedBatchAudit* audit)const {
        auto& w=static_cast<Workspace&>(base);
        const auto isCancelled=[&]{return cancelled.load(std::memory_order_relaxed);};
        const auto cancelledStatus=[]()->Status{return error("alignment cancelled");};
        // A callback's own Failure/exception takes priority over a flag it sets.
        // These are cooperative observation boundaries, not a global commit lock.
        const auto send=[&](FragmentEffects&& effects)->Status {
            if(isCancelled())return cancelledStatus();
            auto status=emit(context,std::move(effects));
            if(std::holds_alternative<Failure>(status))return status;
            return isCancelled()?cancelledStatus():Status{std::monostate{}};
        };
        if(isCancelled())return cancelledStatus();
        if(!w.batch){
            for(auto& raw:input.fragments){
                if(isCancelled())return cancelledStatus();
                auto result=computeSingle(prepare(raw),w,rng);
                if(auto* f=std::get_if<Failure>(&result))return *f;
                auto status=send(std::get<FragmentEffects>(std::move(result)));
                if(std::holds_alternative<Failure>(status))return status;
                if(audit)++audit->scalar_fallbacks;
            }
            return isCancelled()?cancelledStatus():Status{std::monostate{}};
        }
        auto& b=*w.batch;
        struct Cleanup {
            BatchStorage& b;
            ~Cleanup(){for(auto& l:b.lanes)l.clear();for(auto& s:b.ready)s.effects.reset();}
        } cleanup{b};
        struct PendingError {
            std::size_t position;
            std::variant<Failure,std::exception_ptr> value;
            Status propagate()const {
                if(const auto* f=std::get_if<Failure>(&value))return *f;
                std::rethrow_exception(std::get<std::exception_ptr>(value));
            }
        };
        std::size_t next=0,commit=0,active=0,ready=0,turn=0;
        std::optional<PendingError> failure;
        const auto remember=[&](std::size_t position,auto value){
            if(!failure||position<failure->position)
                failure=PendingError{position,std::move(value)};
        };
        const auto flush=[&]()->Status {
            for(;;){
                if(isCancelled())return cancelledStatus();
                if(failure&&commit==failure->position)return failure->propagate();
                Ready* found=nullptr;
                for(auto& slot:b.ready)if(slot.effects&&slot.position==commit){found=&slot;break;}
                if(!found)return std::monostate{};
                auto status=send(std::move(*found->effects));
                found->effects.reset();--ready;
                if(std::holds_alternative<Failure>(status))return status;
                ++commit;
            }
        };
        while(commit<input.fragments.size()){
            if(isCancelled())return cancelledStatus();
            auto status=flush();
            if(std::holds_alternative<Failure>(status))return status;
            if(failure)for(auto& lane:b.lanes)
                if(lane.occupied&&lane.position>failure->position){lane.clear();--active;}
            // Unsupported input runs only after all preceding reads have drained.
            // Its exception is already the earliest error and propagates directly.
            if(!failure&&next<input.fragments.size()&&!bounded(input.fragments[next])&&active==0&&ready==0){
                if(isCancelled())return cancelledStatus();
                auto result=computeSingle(prepare(input.fragments[next]),w,rng);
                if(auto* f=std::get_if<Failure>(&result))return *f;
                status=send(std::get<FragmentEffects>(std::move(result)));
                if(std::holds_alternative<Failure>(status))return status;
                ++next;++commit;if(audit)++audit->scalar_fallbacks;
                continue;
            }
            if(!failure&&ready<16)for(auto& lane:b.lanes){
                if(lane.occupied||next==input.fragments.size()||!bounded(input.fragments[next]))continue;
                if(isCancelled())return cancelledStatus();
                lane.position=next++;lane.occupied=true;++active;
                if(audit){++audit->admitted;if(lane.position>=4)++audit->refilled;audit->maximum_active=std::max(audit->maximum_active,active);}
                try {
                    lane.read.emplace(prepare(input.fragments[lane.position]));
                    if(isCancelled())return cancelledStatus();
                    status=interleaved_->startLane(lane.read->mapping,*w.mapper,*lane.candidate);
                    if(auto* f=std::get_if<Failure>(&status))remember(lane.position,*f);
                } catch(...) { remember(lane.position,std::current_exception()); }
                if(failure){lane.clear();--active;break;}
            }
            if(!active){
                status=flush();if(std::holds_alternative<Failure>(status))return status;
                if(commit==input.fragments.size())break;
                return error("interleaved queue cannot advance");
            }
            if(isCancelled())return cancelledStatus();
            Lane* selected=nullptr;
            if(ready==16){
                for(auto& lane:b.lanes)if(lane.occupied&&(!selected||lane.position<selected->position))selected=&lane;
                if(audit)++audit->backpressure_steps;
            } else for(unsigned n=0;n<4;++n){auto& lane=b.lanes[turn++%4];if(lane.occupied){selected=&lane;break;}}
            auto& lane=*selected;
            const auto position=lane.position;
            Result<FragmentEffects> result;
            try {
                if(!lane.candidate->search->advance())continue;
                if(isCancelled())return cancelledStatus();
                CandidateSet candidates{};
                status=interleaved_->finishLane(*w.mapper,*lane.candidate,candidates);
                if(auto* f=std::get_if<Failure>(&status))result=*f;
                else {
                    if(isCancelled())return cancelledStatus();
                    result=finish(*lane.read,candidates,w,rng);
                }
            } catch(...) {
                remember(position,std::current_exception());lane.clear();--active;
                continue;
            }
            if(audit){++audit->completed;
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
                if(!audit->aggregate_only)
#endif
                audit->completion_order.push_back(position);}
            lane.clear();--active;
            if(auto* f=std::get_if<Failure>(&result)){remember(position,*f);continue;}
            if(failure&&position>failure->position)continue;
            auto effects=std::get<FragmentEffects>(std::move(result));
            if(interleavedEffectsBytes(effects)>effects_limit)
                return error("interleaved owned effects budget invariant",effects.fragment);
            if(position==commit){
                status=send(std::move(effects));
                if(std::holds_alternative<Failure>(status))return status;
                ++commit;
            } else {
                Ready* slot=nullptr;for(auto& candidate:b.ready)if(!candidate.effects){slot=&candidate;break;}
                if(!slot)return error("interleaved ready slots exhausted");
                slot->position=position;slot->effects=std::move(effects);++ready;
                if(audit)audit->maximum_ready=std::max(audit->maximum_ready,ready);
            }
        }
        return isCancelled()?cancelledStatus():Status{std::monostate{}};
    }

    Status computeBatchProgressV2(ReadBatch& input,StageWorkspace& base,LegacyRandomState& rng,
        void* context,OrderedEffects emit,const std::atomic<bool>& cancelled,
        InterleavedBatchAudit* audit)const {
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
        InterleavedDiagnosticTimer batch_timer(audit?&audit->batch_ns:nullptr,audit?&audit->batch_scopes:nullptr);
#endif
        auto& w=static_cast<Workspace&>(base);
        const auto isCancelled=[&]{return cancelled.load(std::memory_order_relaxed);};
        const auto cancelledStatus=[]()->Status{return error("alignment cancelled");};
        // A callback's own Failure/exception takes priority over a flag it sets.
        // These are cooperative observation boundaries, not a global commit lock.
        const auto send=[&](FragmentEffects&& effects)->Status {
            if(isCancelled())return cancelledStatus();
            auto status=emit(context,std::move(effects));
            if(std::holds_alternative<Failure>(status))return status;
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
            if(audit)++audit->emitted;
#endif
            return isCancelled()?cancelledStatus():Status{std::monostate{}};
        };
        if(isCancelled())return cancelledStatus();
        if(!w.batch){
            for(auto& raw:input.fragments){
                if(isCancelled())return cancelledStatus();
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
                InterleavedDiagnosticTimer scalar_timer(audit?&audit->scalar_ns:nullptr,audit?&audit->scalar_scopes:nullptr);
#endif
                auto result=computeSingle(prepare(raw),w,rng);
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
                scalar_timer.stop();
#endif
                if(auto* f=std::get_if<Failure>(&result))return *f;
                auto status=send(std::get<FragmentEffects>(std::move(result)));
                if(std::holds_alternative<Failure>(status))return status;
                if(audit)++audit->scalar_fallbacks;
            }
            return isCancelled()?cancelledStatus():Status{std::monostate{}};
        }
        auto& b=*w.batch;
        struct Cleanup {
            BatchStorage& b;
            ~Cleanup(){for(auto& l:b.lanes)l.clear();for(auto& s:b.ready)s.effects.reset();}
        } cleanup{b};
        struct PendingError {
            std::size_t position;
            std::variant<Failure,std::exception_ptr> value;
            Status propagate()const {
                if(const auto* f=std::get_if<Failure>(&value))return *f;
                std::rethrow_exception(std::get<std::exception_ptr>(value));
            }
        };
        std::size_t next=0,commit=0,active=0,ready=0,turn=0;
        std::optional<PendingError> failure;
        const auto remember=[&](std::size_t position,auto value){
            if(!failure||position<failure->position)
                failure=PendingError{position,std::move(value)};
        };
        const auto flush=[&]()->Status {
            for(;;){
                if(isCancelled())return cancelledStatus();
                if(failure&&commit==failure->position)return failure->propagate();
                Ready* found=nullptr;
                for(auto& slot:b.ready)if(slot.effects&&slot.position==commit){found=&slot;break;}
                if(!found)return std::monostate{};
                auto status=send(std::move(*found->effects));
                found->effects.reset();--ready;
                if(std::holds_alternative<Failure>(status))return status;
                ++commit;
            }
        };
        while(commit<input.fragments.size()){
            if(audit)++audit->management_passes;
            if(isCancelled())return cancelledStatus();
            auto status=flush();
            if(std::holds_alternative<Failure>(status))return status;
            if(failure)for(auto& lane:b.lanes)
                if(lane.occupied&&lane.position>failure->position){lane.clear();--active;}
            // Unsupported input runs only after all preceding reads have drained.
            // Its exception is already the earliest error and propagates directly.
            if(!failure&&next<input.fragments.size()&&!bounded(input.fragments[next])&&active==0&&ready==0){
                if(isCancelled())return cancelledStatus();
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
                InterleavedDiagnosticTimer scalar_timer(audit?&audit->scalar_ns:nullptr,audit?&audit->scalar_scopes:nullptr);
#endif
                auto result=computeSingle(prepare(input.fragments[next]),w,rng);
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
                scalar_timer.stop();
#endif
                if(auto* f=std::get_if<Failure>(&result))return *f;
                status=send(std::get<FragmentEffects>(std::move(result)));
                if(std::holds_alternative<Failure>(status))return status;
                ++next;++commit;if(audit)++audit->scalar_fallbacks;
                continue;
            }
            if(!failure&&ready<16)for(auto& lane:b.lanes){
                if(lane.occupied||next==input.fragments.size()||!bounded(input.fragments[next]))continue;
                if(isCancelled())return cancelledStatus();
                lane.position=next++;lane.occupied=true;++active;
                if(audit){++audit->admitted;if(lane.position>=4)++audit->refilled;audit->maximum_active=std::max(audit->maximum_active,active);}
                try {
                    lane.read.emplace(prepare(input.fragments[lane.position]));
                    if(isCancelled())return cancelledStatus();
                    status=interleaved_->startLane(lane.read->mapping,*w.mapper,*lane.candidate);
                    if(auto* f=std::get_if<Failure>(&status))remember(lane.position,*f);
                } catch(...) { remember(lane.position,std::current_exception()); }
                if(failure){lane.clear();--active;break;}
            }
            if(!active){
                status=flush();if(std::holds_alternative<Failure>(status))return status;
                if(commit==input.fragments.size())break;
                return error("interleaved queue cannot advance");
            }
            // Until advance completes or throws, next/commit/active/ready and
            // occupied positions are invariant. Keep queue management outside
            // this loop; a full ready queue pins the earliest active read.
            Lane* pinned=nullptr;
            if(ready==16)for(auto& candidate:b.lanes)
                if(candidate.occupied&&(!pinned||candidate.position<pinned->position))pinned=&candidate;
            Lane* selected=nullptr;
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
            const auto callbackSum=[&]{std::uint64_t n=0;for(const auto& lane:b.lanes)n+=lane.candidate->audit.probe.callback_ns;return n;};
            const auto callbacks_before=audit?callbackSum():0;
            InterleavedDiagnosticTimer progress_timer(audit?(pinned?&audit->pinned_ns:&audit->normal_ns):nullptr,audit?&audit->progress_scopes:nullptr);
#endif
            for(;;){
                if(isCancelled())return cancelledStatus();
                if(pinned){selected=pinned;if(audit)++audit->backpressure_steps;}
                else for(unsigned n=0;n<4;++n){auto& candidate=b.lanes[turn++%4];if(candidate.occupied){selected=&candidate;break;}}
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
                if(audit&&!pinned)++audit->normal_steps[active-1];
#endif
                try {
                    if(selected->candidate->search->advance())break;
                } catch(...) {
                    remember(selected->position,std::current_exception());selected->clear();--active;
                    selected=nullptr;break;
                }
            }
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
            progress_timer.stop();
            if(audit){const auto nested=callbackSum()-callbacks_before;(pinned?audit->callback_pinned_ns:audit->callback_normal_ns)+=nested;}
#endif
            if(!selected)continue;
            // In particular, a pair acceptance owns shared trial only until
            // this immediate finish. Never advance another lane before taking it.
            auto& lane=*selected;
            const auto position=lane.position;
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
            InterleavedDiagnosticTimer completion_timer(audit?&audit->completion_ns:nullptr,audit?&audit->completion_scopes:nullptr);
#endif
            Result<FragmentEffects> result;
            try {
                if(isCancelled())return cancelledStatus();
                CandidateSet candidates{};
                status=interleaved_->finishLane(*w.mapper,*lane.candidate,candidates);
                if(auto* f=std::get_if<Failure>(&status))result=*f;
                else {
                    if(isCancelled())return cancelledStatus();
                    result=finish(*lane.read,candidates,w,rng);
                }
            } catch(...) {
                remember(position,std::current_exception());lane.clear();--active;
                continue;
            }
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
            completion_timer.stop();
            if(audit){const auto& probe=lane.candidate->audit.probe;
                audit->whole_reads+=bool(probe.whole.hit);audit->pair_reads+=probe.accepted;
                audit->regular_reads+=!probe.whole.hit&&!probe.accepted;audit->callback_attempts+=probe.attempted;
            }
#endif
            if(audit){++audit->completed;
#ifdef KRINON_INTERLEAVE_DIAGNOSTIC
                if(!audit->aggregate_only)
#endif
                audit->completion_order.push_back(position);}
            lane.clear();--active;
            if(auto* f=std::get_if<Failure>(&result)){remember(position,*f);continue;}
            if(failure&&position>failure->position)continue;
            auto effects=std::get<FragmentEffects>(std::move(result));
            if(interleavedEffectsBytes(effects)>effects_limit)
                return error("interleaved owned effects budget invariant",effects.fragment);
            if(position==commit){
                status=send(std::move(effects));
                if(std::holds_alternative<Failure>(status))return status;
                ++commit;
            } else {
                Ready* slot=nullptr;for(auto& candidate:b.ready)if(!candidate.effects){slot=&candidate;break;}
                if(!slot)return error("interleaved ready slots exhausted");
                slot->position=position;slot->effects=std::move(effects);++ready;
                if(audit)audit->maximum_ready=std::max(audit->maximum_ready,ready);
            }
        }
        return isCancelled()?cancelledStatus():Status{std::monostate{}};
    }

};
}
std::array<std::size_t,3> interleavedPipelineObjectSizes() noexcept{return {sizeof(Workspace),sizeof(BatchStorage),sizeof(Lane)};}
InterleavedObjectBudget interleavedObjectBudget() noexcept {
    const auto seed=interleavedSeedObjectSizes();
    // Requests/capacities only. SSO is already in fixed objects. Allocator chunks,
    // free arena and compiler/runtime spill are deliberately not this metric.
    const auto mapped=16*sizeof(SamRecord)+10*(2*1025+2*256+64*sizeof(CigarOperation)+4*sizeof(SamAuxField))+256*sizeof(JunctionObservation)+256*sizeof(QualityCount);
    const auto realloc=8*sizeof(SamRecord)+32*sizeof(CigarOperation)+128*sizeof(JunctionObservation)+128*sizeof(QualityCount)+2*sizeof(SamAuxField);
    // A conservative inventory across computeBatch -> finish -> finalize ->
    // projector/collect: at most eight live value wrappers of any one result
    // category, four selected/candidate containers, two pending/current errors.
    // This overcounts old-stage fixed values rather than subtracting them.
    const auto locals=8*sizeof(Result<FragmentEffects>)+8*sizeof(Status)+4*sizeof(SelectionResult)+4*sizeof(Result<FilterDecision>)+4*sizeof(CandidateSet)+4*sizeof(std::optional<std::pair<std::size_t,std::variant<Failure,std::exception_ptr>>>)+16*sizeof(std::size_t)+64*sizeof(void*)+sizeof(void*); // V2 pinned lane, no new owner.
    return {sizeof(Workspace)+sizeof(BatchStorage)+4*(sizeof(InterleavedCandidateLane)+seed[0]+seed[1]+seed[2]),
        4*(1000*(sizeof(Seed)+sizeof(SuffixSeedPiece))+20*sizeof(SplitSegment)+12*sizeof(SuffixSeedPrefix)),
        4*(2049+513+256+1024+513+3*255+sizeof(PreparedMate)),
        4*(3*32+65)+sizeof("interleaved-se-4-v1"),
        17*mapped,realloc,locals,
        2*129, // Pending/current copies of this module's fixed messages, <=128.
        sizeof(Pipeline)+32+sizeof(std::string)+3*sizeof(std::int32_t)+26};
}
std::size_t interleavedEffectsBytes(const FragmentEffects& e){
    const auto stringBytes=[](const std::string& s){return s.capacity()>15?s.capacity()+1+16:0;};
    const auto allocation=[](std::size_t n){return n?n+16:0;};
    std::size_t n=sizeof(e)+allocation(e.junctions.ordered.capacity()*sizeof(JunctionObservation))+allocation(e.output.records.capacity()*sizeof(SamRecord))+allocation(e.output.unmapped.capacity()*sizeof(UnmappedFastxRecord));
    for(const auto& r:e.output.records){n+=stringBytes(r.qname)+stringBytes(r.rname)+stringBytes(r.rnext)+stringBytes(r.sequence)+stringBytes(r.quality)+allocation(r.cigar.capacity()*sizeof(CigarOperation))+allocation(r.tags.capacity()*sizeof(SamAuxField));for(const auto& t:r.tags)n+=stringBytes(t.encoded_value);}
    for(const auto& x:e.output.unmapped)n+=stringBytes(x.encoded_record);for(const auto& q:e.quality.by_mate)n+=allocation(q.capacity()*sizeof(QualityCount));return n;
}
Result<SeInterleaveMode> seInterleaveFromEnvironment(){const auto* env=std::getenv("KRINON_SE_INTERLEAVE");const std::string_view value=env?env:"off";if(value=="off")return SeInterleaveMode::Off;if(value=="4")return SeInterleaveMode::Four;return Failure{ErrorKind::Config,Stage::Plan,{},1,"KRINON_SE_INTERLEAVE must be off or 4"};}
Result<std::shared_ptr<const ISingleReadPipeline>> bindInterleavedSinglePipeline(ReferenceLease reference,SingleKernelBundle bundle,const SinglePipelineConfig& config,std::shared_ptr<const ISingleReadPipeline> original,SeInterleaveMode mode,bool runtime_eligible){
    return bindInterleavedSinglePipelineWithSchedule(std::move(reference),std::move(bundle),config,std::move(original),mode,runtime_eligible,InterleavedSchedule::ProgressV2);
}
Result<std::shared_ptr<const ISingleReadPipeline>> bindInterleavedSinglePipelineWithSchedule(ReferenceLease reference,SingleKernelBundle bundle,const SinglePipelineConfig& config,std::shared_ptr<const ISingleReadPipeline> original,SeInterleaveMode mode,bool runtime_eligible,InterleavedSchedule schedule){
    if(mode==SeInterleaveMode::Off)return original;
    bool eligible=runtime_eligible&&dynamic_cast<const InterleavedCandidateMapper*>(bundle.mapper.get())&&bundle.mapper->backendId()=="anchor-pair-se-v1"&&dynamic_cast<const InterleavedCandidateMapper*>(bundle.mapper.get())->interleavedMetadataBounded()&&isStarAlignmentSelector(*bundle.selection)&&bundle.sam->backendId()=="star-2.7.11b-single-sam-v1"&&supported(config);
    if(reference)for(const auto& chr:reference->view().metadata->chromosomes)eligible=eligible&&chr.name.size()<=1024;
    if(!eligible){std::fprintf(stderr,"se_interleave requested=4 actual=off reason=unsupported_binding_or_config\n");return original;}
    std::fprintf(stderr,"se_interleave requested=4 actual=4 candidate=anchor-pair seed=legacy_byte lanes=4 ready_slots=16 object_requested_worker_limit=2097152 object_requested_total32_limit=67108864 scope=controlled_objects_capacity_not_RSS schedule=%s\n",schedule==InterleavedSchedule::StageV1?"stage-v1":"progress-v2");
    return std::shared_ptr<const ISingleReadPipeline>(std::make_shared<Pipeline>(std::move(reference),std::move(bundle),config,schedule));
}
}
