#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
namespace krinon::star2711b::krinon_stitch {
// Explicit diagnostic scope only. No retained paths or additional graph.
struct ShapeWork {
 std::uint64_t build_ns=0, search_ns=0, finish_ns=0, solve_ns=0;
 std::uint64_t pairs=0, expanded=0, finals=0, rejected=0;
 std::uint64_t states=0, histories=0, graph_nodes=0, successful_records=0;
};
struct ShapeGroup {
 std::uint64_t reads=0,windows=0,seeds=0,distinct=0,merged=0,overflow_ends=0,anchored_windows=0,maximum_endpoint_states=0;
 std::array<std::uint64_t,16> anchor_position_hist{}; // floor(log2(position+1)), absent separate
 std::array<std::uint64_t,15> endpoint_hist{}; // exact 0..8, then9..16/32/64/256/>256, unused14
 ShapeWork work{};
 std::array<std::uint64_t,3> read_stage_ns{};
 void add(const ShapeGroup&) noexcept;
};
struct ShapeTotals {
 std::uint64_t affected_reads=0; std::array<std::uint64_t,3> affected_read_stage_ns{};
 std::uint64_t reads=0,failed_reads=0,failed_windows=0,fast_unique_reads=0,observer_ns=0,window_observer_ns=0;
 std::array<std::uint64_t,3> stage_ns{};
 std::array<ShapeGroup,7> groups{}; // <=2seed, <=8, 9..16,17..32,33..64,65..256,>256
 bool invalid=false;
 void add(const ShapeTotals&) noexcept;
 void write(std::ostream&) const;
};
struct ShapeObserver {
 static constexpr std::size_t capacity=16384;
 std::array<std::uint32_t,capacity> endpoint{};
 ShapeTotals totals{};
 std::array<bool,7> read_groups{};
 std::uint32_t seeds=0,processed=0,max_endpoint=0; std::uint64_t distinct=0,merged=0,success_records=0;
 bool in_window=false,anchored=false; unsigned anchor_bin=0;
 void beginRead() noexcept;
 void endRead(const std::array<std::uint64_t,3>&,bool failed,bool fast_unique) noexcept;
 void beginWindow(std::size_t,std::int64_t anchor) noexcept;
 void newState(std::uint32_t) noexcept;
 void duplicate() noexcept {++merged;}
 void process(std::uint32_t) noexcept;
 void successfulRecord() noexcept {++success_records;}
 void endWindow(ShapeWork,bool completed) noexcept;
};
ShapeObserver* activePathShape() noexcept;
class ShapeScope {
 ShapeObserver* previous_;
public:
 explicit ShapeScope(ShapeObserver&) noexcept;
 ~ShapeScope();
 ShapeScope(const ShapeScope&)=delete;
};
// Runs at solve scope exit, including exceptions; observer timing never enters
// any phase timestamp. Failed windows are counted, not assigned opportunity.
class ShapeWindowScope {
 ShapeObserver* observer_; ShapeWork& work_; bool& complete_;
public:
 ShapeWindowScope(ShapeObserver* o,ShapeWork& w,bool& c):observer_(o),work_(w),complete_(c){}
 ~ShapeWindowScope(){if(observer_)observer_->endWindow(work_,complete_);}
};
}
