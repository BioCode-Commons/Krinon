#include "../../runtime/alignment_scheduler.hpp"
#include "../../splice_junction/star_junction.hpp"
#include <atomic>
#include <chrono>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <sstream>
#include <thread>

using namespace krinon::star2711b;
namespace {
Failure injected() { return {ErrorKind::Input, Stage::Input, {}, 1, "injected"}; }
struct Workspace final : StageWorkspace {
    WorkspaceIdentity id{"test", 1, "test"};
    const WorkspaceIdentity& identity() const noexcept override { return id; }
    void reset() noexcept override {}
};
struct Source final : IReadSource {
    const std::uint64_t count, bound;
    const bool parallel;
    std::atomic<std::uint64_t> current{0}, committed{0};
    std::atomic<bool> cancelled{false};
    unsigned failure;
    std::vector<std::thread::id> owners;
    Source(unsigned n, unsigned threads, bool p, unsigned f)
        : count(n), bound(2*threads), parallel(p), failure(f), owners(n) {}
    bool concurrentReads() const noexcept override { return parallel; }
    Result<std::optional<ReadBatch>> next(std::uint64_t) override {
        const auto id = current.fetch_add(1);
        if (failure == 1 && id == 200) return injected();
        // A second caller waits inside next until compute fails and cancels input.
        if (failure == 6 && id > 0) {
            cancelled.wait(false);
            return injected();
        }
        if (id >= count) return std::optional<ReadBatch>{};
        if (id >= committed.load() + bound) throw std::runtime_error("unbounded batches");
        owners[id] = std::this_thread::get_id();
        RawFragment raw{}; raw.id = {0,id};
        return std::optional<ReadBatch>{ReadBatch{{id}, {std::move(raw)}}};
    }
    void cancel() noexcept override { cancelled.store(true); cancelled.notify_all(); }
};
struct Sink final : IOutputSink {
    Source& source;
    bool parallel, finished=false, cancelled=false;
    unsigned failure;
    std::mutex mutex;
    std::vector<bool> seen;
    std::vector<std::uint64_t> order;
    Sink(Source& s, bool p, unsigned f) : source(s), parallel(p), failure(f), seen(s.count) {}
    bool concurrentWrites() const noexcept override { return parallel; }
    Status begin(std::span<const std::byte>) override { return std::monostate{}; }
    Status submit(OutputBatch&& batch) override {
        if (source.owners[batch.batch.value] != std::this_thread::get_id())
            throw std::runtime_error("batch moved off producer");
        if (failure == 2 && batch.batch.value == 200) return injected();
        std::lock_guard lock(mutex);
        if (seen.at(batch.batch.value) || batch.fragments.size()!=1)
            throw std::runtime_error("duplicate or incomplete batch");
        seen[batch.batch.value]=true;
        order.push_back(batch.batch.value);
        ++source.committed;
        source.committed.notify_all();
        return std::monostate{};
    }
    Status finish(std::span<const std::byte> sj, const WorkerStatistics& stats) override {
        if (failure == 5) return injected();
        if (stats.totals.reads!=source.committed || source.committed!=source.count)
            throw std::runtime_error("statistics or output lost a batch");
        if (source.count) {
            std::string table(reinterpret_cast<const char*>(sj.data()),sj.size());
            std::istringstream row(table);
            std::string chr; unsigned start,end,strand,motif,annotation,unique,multiple,overhang;
            if (!(row>>chr>>start>>end>>strand>>motif>>annotation>>unique>>multiple>>overhang) ||
                annotation!=1 || unique!=source.count || multiple!=0)
                throw std::runtime_error("junction reduction lost input order or observations");
        }
        finished=true;
        return std::monostate{};
    }
    void cancel() noexcept override { cancelled=true; }
};
void run(unsigned threads, unsigned failure, unsigned count, bool parallel_in, bool parallel_out) {
    Source source(count,threads,parallel_in,failure);
    Sink sink(source,parallel_out,failure);
    ReferenceMetadata metadata{{{ChromosomeId{0},"chr",GenomeOffset{0},100}},GenomeOffset{100},"test"};
    auto result=runParallelAlignment(source,sink,{},defaultStarSjOutputConfig(),metadata,threads,1,
        [failure]() -> Result<std::unique_ptr<StageWorkspace>> {
            if (failure==4) return injected();
            return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>());
        },
        [&](RawFragment&& raw,StageWorkspace&,LegacyRandomState&) -> Result<FragmentEffects> {
            if ((failure==3 && raw.id.ordinal==200) || failure==6) return injected();
            if (source.owners[raw.id.ordinal]!=std::this_thread::get_id())
                throw std::runtime_error("compute moved off input worker");
            if (threads>1 && raw.id.ordinal==0) source.committed.wait(0);
            if (raw.id.ordinal%97==0) std::this_thread::sleep_for(std::chrono::milliseconds(2));
            FragmentEffects effects{};effects.fragment=raw.id;effects.junctions.fragment=raw.id;
            effects.statistics.reads=1;
            // Only the first input observation is annotated: reducing completion
            // order would see its annotation increase and must fail.
            effects.junctions.ordered.push_back({{GenomeOffset{10},10},Strand::Plus,
                static_cast<Motif>(1),static_cast<std::uint8_t>(raw.id.ordinal==0),12,true});
            SamRecord record{};record.fragment=raw.id;record.qname=std::to_string(raw.id.ordinal);
            record.sequence="A";record.quality="I";record.rname="*";record.rnext="*";
            effects.output.records.push_back(std::move(record));return effects;
        });
    if (failure) {
        if (!std::holds_alternative<Failure>(result) || !source.cancelled || !sink.cancelled)
            throw std::runtime_error("failure did not cancel participants");
    } else {
        auto* report=std::get_if<ParallelAlignReport>(&result);
        if (!report || report->fragments!=count || report->sam_records!=count || !sink.finished)
            throw std::runtime_error("alignment did not finish");
    }
}
void batchFailure(unsigned mode){
 struct BatchSource final:IReadSource {
  std::atomic<unsigned> next_id{0};std::atomic<bool> cancelled{false};unsigned count;
  explicit BatchSource(unsigned n):count(n){}
  bool concurrentReads()const noexcept override{return true;}
  Result<std::optional<ReadBatch>> next(std::uint64_t)override{const auto n=next_id.fetch_add(1);if(n>=count)return std::optional<ReadBatch>{};ReadBatch batch{{n},{}};for(unsigned i=0;i<3;++i){RawFragment f{};f.id={0,n*3+i};batch.fragments.push_back(std::move(f));}return std::optional<ReadBatch>{std::move(batch)};}
  void cancel()noexcept override{cancelled=true;}
 } source(mode==3?2:1);
 struct BatchSink final:IOutputSink {
  std::atomic<unsigned> submitted{0};bool cancelled=false,finished=false;
  Status begin(std::span<const std::byte>)override{return std::monostate{};}
  Status submit(OutputBatch&&)override{++submitted;return std::monostate{};}
  Status finish(std::span<const std::byte>,const WorkerStatistics&)override{finished=true;return std::monostate{};}
  void cancel()noexcept override{cancelled=true;}
 } sink;
 ReferenceMetadata metadata{{{ChromosomeId{0},"chr",GenomeOffset{0},100}},GenomeOffset{100},"test"};std::atomic<bool> ready=false;std::atomic<unsigned> accepted=0;
 BatchComputer compute=[&](ReadBatch& task,StageWorkspace&,LegacyRandomState&,void* context,EffectsConsumer emit,const std::atomic<bool>& stopped)->Status{
  FragmentEffects e{};e.fragment=task.fragments[0].id;e.junctions.fragment=e.fragment;
  auto status=emit(context,std::move(e));if(std::holds_alternative<Failure>(status))return status;++accepted;
  if(mode==3){if(task.id.value==0){while(!ready.load())std::this_thread::yield();return injected();}ready=true;while(!stopped.load())std::this_thread::yield();return std::monostate{};}
  if(mode==2)throw std::runtime_error("batch injected exception");return injected();
 };
 auto result=runParallelAlignment(source,sink,{},defaultStarSjOutputConfig(),metadata,mode==3?2:1,1,
  []()->Result<std::unique_ptr<StageWorkspace>>{return std::unique_ptr<StageWorkspace>(std::make_unique<Workspace>());},
  [](RawFragment&&,StageWorkspace&,LegacyRandomState&)->Result<FragmentEffects>{throw std::runtime_error("unexpected scalar call");},compute);
 if(!std::holds_alternative<Failure>(result)||sink.submitted||!source.cancelled||!sink.cancelled||sink.finished||accepted!=(mode==3?2:1))throw std::runtime_error("failed/cancelled batch was published or reduction finished");
 std::cout<<"batch scheduler mode="<<mode<<" local_effects="<<accepted<<" submits="<<sink.submitted<<" cancelled=1 finished=0\n";
}

}
int main() {
    try {
        for(unsigned mode:{1u,2u,3u})batchFailure(mode);
        for (unsigned threads : {1U,32U}) for (bool input : {false,true}) for (bool output : {false,true}) {
            run(threads,0,0,input,output);
            for (unsigned f=0;f<=5;++f) run(threads,f,1000,input,output);
        }
        run(32,6,1000,true,true);
    } catch (const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; }
}
