#include "path_shape.hpp"
#include <algorithm>
#include <chrono>
#include <bit>
#include <ostream>
namespace krinon::star2711b::krinon_stitch {
namespace {
thread_local ShapeObserver* current=nullptr;
using Clock=std::chrono::steady_clock;
std::uint64_t elapsed(Clock::time_point p){return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-p).count();}
void addWork(ShapeWork& a,const ShapeWork& b){
#define SUM(n) a.n+=b.n
 SUM(build_ns);SUM(search_ns);SUM(finish_ns);SUM(solve_ns);SUM(pairs);SUM(expanded);SUM(finals);SUM(rejected);SUM(successful_records);
#undef SUM
 a.states=std::max(a.states,b.states);a.histories=std::max(a.histories,b.histories);a.graph_nodes=std::max(a.graph_nodes,b.graph_nodes);
}
unsigned bin(std::uint32_t n){return n<=8?n:n<=16?9:n<=32?10:n<=64?11:n<=256?12:13;}
}
ShapeObserver* activePathShape() noexcept{return current;}
ShapeScope::ShapeScope(ShapeObserver& o) noexcept:previous_(current){current=&o;}
ShapeScope::~ShapeScope(){current=previous_;}
void ShapeGroup::add(const ShapeGroup& b) noexcept {
 maximum_endpoint_states=std::max(maximum_endpoint_states,b.maximum_endpoint_states);
 reads+=b.reads;windows+=b.windows;seeds+=b.seeds;distinct+=b.distinct;merged+=b.merged;overflow_ends+=b.overflow_ends;anchored_windows+=b.anchored_windows;
 for(unsigned i=0;i<anchor_position_hist.size();++i)anchor_position_hist[i]+=b.anchor_position_hist[i];
 for(unsigned i=0;i<endpoint_hist.size();++i)endpoint_hist[i]+=b.endpoint_hist[i];
 for(unsigned i=0;i<3;++i)read_stage_ns[i]+=b.read_stage_ns[i];addWork(work,b.work);
}
void ShapeTotals::add(const ShapeTotals& b) noexcept {affected_reads+=b.affected_reads;for(unsigned i=0;i<3;++i)affected_read_stage_ns[i]+=b.affected_read_stage_ns[i];reads+=b.reads;failed_reads+=b.failed_reads;failed_windows+=b.failed_windows;fast_unique_reads+=b.fast_unique_reads;observer_ns+=b.observer_ns;window_observer_ns+=b.window_observer_ns;invalid|=b.invalid;for(unsigned i=0;i<3;++i)stage_ns[i]+=b.stage_ns[i];for(unsigned i=0;i<7;++i)groups[i].add(b.groups[i]);}
void ShapeObserver::beginRead() noexcept {const auto t=Clock::now();if(in_window)totals.invalid=true;read_groups.fill(false);totals.observer_ns+=elapsed(t);}
void ShapeObserver::endRead(const std::array<std::uint64_t,3>& stage,bool failed,bool fast) noexcept {const auto t=Clock::now();if(std::any_of(read_groups.begin()+2,read_groups.end(),[](bool b){return b;})){++totals.affected_reads;for(unsigned i=0;i<3;++i)totals.affected_read_stage_ns[i]+=stage[i];}++totals.reads;totals.failed_reads+=failed;totals.fast_unique_reads+=fast;for(unsigned i=0;i<3;++i)totals.stage_ns[i]+=stage[i];for(unsigned g=0;g<7;++g)if(read_groups[g]){++totals.groups[g].reads;for(unsigned i=0;i<3;++i)totals.groups[g].read_stage_ns[i]+=stage[i];}totals.observer_ns+=elapsed(t);}
void ShapeObserver::beginWindow(std::size_t n,std::int64_t anchor) noexcept {const auto t=Clock::now();if(in_window||n>capacity)totals.invalid=true;in_window=true;seeds=static_cast<std::uint32_t>(std::min(n,capacity));std::fill_n(endpoint.begin(),seeds,0);processed=0;max_endpoint=0;distinct=merged=success_records=0;anchored=anchor>=0;anchor_bin=anchored?std::min(15u,static_cast<unsigned>(std::bit_width(static_cast<unsigned>(anchor)+1)-1)):0;const auto dt=elapsed(t);totals.observer_ns+=dt;totals.window_observer_ns+=dt;}
void ShapeObserver::newState(std::uint32_t end) noexcept {if(!in_window||end>=seeds||end<processed||endpoint[end]==UINT32_MAX){totals.invalid=true;return;}++endpoint[end];++distinct;}
void ShapeObserver::process(std::uint32_t end) noexcept {if(!in_window||end!=processed||end>=seeds){totals.invalid=true;return;}max_endpoint=std::max(max_endpoint,endpoint[end]);++processed;}
void ShapeObserver::endWindow(ShapeWork w,bool completed) noexcept {
 const auto t=Clock::now();if(!in_window)totals.invalid=true;in_window=false;
 if(!completed){++totals.failed_windows;const auto dt=elapsed(t);totals.observer_ns+=dt;totals.window_observer_ns+=dt;return;}
 if(seeds>2&&processed!=seeds)totals.invalid=true;
 // <=2 shortcut has no state hash/record pass; counts are actual visited paths,
 // supplied by its emit hook, not guessed from graph edges.
 max_endpoint=0;for(unsigned i=0;i<seeds;++i)max_endpoint=std::max(max_endpoint,endpoint[i]);
 const unsigned g=seeds<=2?0:max_endpoint<=8?1:bin(max_endpoint)-7;
 auto& a=totals.groups[g];a.maximum_endpoint_states=std::max(a.maximum_endpoint_states,std::uint64_t(max_endpoint));++a.windows;a.seeds+=seeds;a.distinct+=distinct;a.merged+=merged;a.anchored_windows+=anchored;if(anchored)++a.anchor_position_hist[anchor_bin];
 for(unsigned i=0;i<seeds;++i){++a.endpoint_hist[bin(endpoint[i])];a.overflow_ends+=endpoint[i]>8;}
 w.successful_records=success_records;addWork(a.work,w);read_groups[g]=true;
 if(w.search_ns+w.finish_ns+w.build_ns>w.solve_ns)totals.invalid=true;
 const auto dt=elapsed(t);totals.observer_ns+=dt;totals.window_observer_ns+=dt;
}
void ShapeTotals::write(std::ostream& o)const {
 o<<"{\"affected_reads\":"<<affected_reads<<",\"affected_read_stage_ns\":["<<affected_read_stage_ns[0]<<','<<affected_read_stage_ns[1]<<','<<affected_read_stage_ns[2]<<"],\"reads\":"<<reads<<",\"failed_reads\":"<<failed_reads<<",\"failed_windows\":"<<failed_windows<<",\"fast_unique_reads\":"<<fast_unique_reads<<",\"observer_begin_end_ns\":"<<observer_ns<<",\"window_observer_ns_nested_in_stitch\":"<<window_observer_ns<<",\"invalid\":"<<(invalid?"true":"false")<<",\"stage_ns\":["<<stage_ns[0]<<','<<stage_ns[1]<<','<<stage_ns[2]<<"],\"groups\":[";
 for(unsigned i=0;i<groups.size();++i){if(i)o<<',';const auto& a=groups[i];o<<'{';
#define FIELD(n) o<<"\"" #n "\":"<<a.n<<','
 FIELD(reads);FIELD(windows);FIELD(seeds);FIELD(distinct);FIELD(merged);FIELD(overflow_ends);FIELD(anchored_windows);FIELD(maximum_endpoint_states);
#undef FIELD
 o<<"\"anchor_position_hist\":[";for(unsigned j=0;j<a.anchor_position_hist.size();++j){if(j)o<<',';o<<a.anchor_position_hist[j];}o<<"],\"endpoint_hist\":[";for(unsigned j=0;j<a.endpoint_hist.size();++j){if(j)o<<',';o<<a.endpoint_hist[j];}o<<"],\"read_stage_ns\":["<<a.read_stage_ns[0]<<','<<a.read_stage_ns[1]<<','<<a.read_stage_ns[2]<<"],\"work\":{";
#define WORK(n) o<<"\"" #n "\":"<<a.work.n<<','
 WORK(build_ns);WORK(search_ns);WORK(finish_ns);WORK(solve_ns);WORK(pairs);WORK(expanded);WORK(finals);WORK(rejected);WORK(states);WORK(histories);WORK(graph_nodes);
#undef WORK
 o<<"\"successful_records\":"<<a.work.successful_records<<"}}";
 }o<<"]}";
}
}
