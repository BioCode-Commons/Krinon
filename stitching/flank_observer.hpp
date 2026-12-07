#pragma once
// Diagnostic-only: this header is never included by ordinary preprocessing.
#include "krinon_state.hpp"
#include <chrono>
#include <exception>
#include <ostream>
namespace krinon::star2711b::krinon_stitch {
struct FlankBucket {std::uint64_t calls=0,ns=0,positions=0;};
enum FlankClass : unsigned { First, FullDifferent, FullSame, PartialNew, ZeroShort, FlankClasses };
struct FlankTotals {
 std::uint64_t reads=0,whole=0,pair=0,regular=0,failed_reads=0,mapping_ns=0,windows=0,failed_windows=0,unsupported=0,overflow=0,collisions=0,invalid=0;
 std::uint64_t calls=0,hits=0,misses=0,miss_ns=0,overflow_ns=0,overflow_positions=0,scan_positions=0,key_max_positions=0,overlap_positions=0,new_positions=0,D_ns=0;
 std::uint64_t zero_requested=0,padding_stop=0,spacer_stop=0,budget_stop=0,zero_scan=0,short_scan=0,timer_pairs=0;
 std::array<FlankBucket,FlankClasses> bucket{};
 void add(const FlankTotals&)noexcept;void write(std::ostream&)const;
};
struct FlankEntry {
 std::uint64_t generation=0,read=0,genome=0,length=0,first_length=0,first_mismatches=0,kmax=0,visits=0;
 int step=0;bool forced=false;
};
class FlankObserver {
public:
 FlankTotals totals,window;
 std::array<FlankEntry,256> entries{};
 std::uint64_t generation=0;
 // Borrowed identities only; cleared on every window exit, never dereferenced.
 std::uintptr_t sequence_identity=0,genome_identity=0;
 std::size_t sequence_size=0,genome_size=0;
 bool in_window=false,in_finish=false,supported=false;
 void beginWindow(const TransitionEngine&,bool eligible)noexcept;
 void endWindow(bool complete)noexcept;
 bool accepts(const TransitionEngine&,const ExtensionKey&)noexcept;
 void miss(const ExtensionKey&,std::uint64_t k,std::uint64_t ns,unsigned stop)noexcept;
};
FlankObserver* activeFlank()noexcept;
class FlankScope {
 FlankObserver* old_;FlankObserver& observer_;
public:explicit FlankScope(FlankObserver&)noexcept;~FlankScope();FlankScope(const FlankScope&)=delete;
};
class FlankWindowScope {
 FlankObserver* observer_;bool complete_=false;
public:FlankWindowScope(const TransitionEngine&,bool eligible)noexcept;~FlankWindowScope();void complete()noexcept{complete_=true;}
};
class FlankFinishScope {
 FlankObserver* observer_;bool old_=false;
public:FlankFinishScope()noexcept;~FlankFinishScope();
};
// Counts paired sequence/reference positions actually read. Padding/absent
// stops before reading sequence, so contributes no pair; spacer/N do contribute.
struct FlankMiss {
 FlankObserver* observer=nullptr;std::uint64_t positions=0;unsigned stop=0;
 std::chrono::steady_clock::time_point start{};
 FlankMiss(FlankObserver*,const TransitionEngine&,const ExtensionKey&)noexcept;
 void finish(const ExtensionKey&)noexcept;
};
static_assert(sizeof(FlankObserver)+4096<65536);
}
