#include "flank_observer.hpp"
#include "krinon_match_run.hpp"
#include <algorithm>
namespace krinon::star2711b::krinon_stitch {
namespace {thread_local FlankObserver* current=nullptr;}
FlankObserver* activeFlank()noexcept{return current;}
void FlankTotals::add(const FlankTotals& x)noexcept {
#define F(n) n+=x.n
 F(reads);F(whole);F(pair);F(regular);F(failed_reads);F(mapping_ns);F(windows);F(failed_windows);F(unsupported);F(overflow);F(collisions);F(invalid);F(calls);F(hits);F(misses);F(miss_ns);F(overflow_ns);F(overflow_positions);F(scan_positions);F(key_max_positions);F(overlap_positions);F(new_positions);F(D_ns);F(zero_requested);F(padding_stop);F(spacer_stop);F(budget_stop);F(zero_scan);F(short_scan);F(timer_pairs);
#undef F
 for(unsigned i=0;i<FlankClasses;++i){bucket[i].calls+=x.bucket[i].calls;bucket[i].ns+=x.bucket[i].ns;bucket[i].positions+=x.bucket[i].positions;}
}
void FlankTotals::write(std::ostream& o)const {
 o<<'{';
#define F(n) o<<"\"" #n "\":"<<n<<','
 F(reads);F(whole);F(pair);F(regular);F(failed_reads);F(mapping_ns);F(windows);F(failed_windows);F(unsupported);F(overflow);F(collisions);F(invalid);F(calls);F(hits);F(misses);F(miss_ns);F(overflow_ns);F(overflow_positions);F(scan_positions);F(key_max_positions);F(overlap_positions);F(new_positions);F(D_ns);F(zero_requested);F(padding_stop);F(spacer_stop);F(budget_stop);F(zero_scan);F(short_scan);F(timer_pairs);
#undef F
 const char* names[]={"first","full_different_context","full_same_context","partial_new","zero_or_short"};o<<"\"buckets\":{";
 for(unsigned i=0;i<FlankClasses;++i){if(i)o<<',';o<<'"'<<names[i]<<"\":{\"calls\":"<<bucket[i].calls<<",\"ns\":"<<bucket[i].ns<<",\"positions\":"<<bucket[i].positions<<'}';}o<<"}}";
}
FlankScope::FlankScope(FlankObserver& o)noexcept:old_(current),observer_(o){if(old_||o.in_window){++o.totals.invalid;}current=&o;}
FlankScope::~FlankScope(){if(observer_.in_window){++observer_.totals.invalid;observer_.endWindow(false);}current=old_;}
void FlankObserver::beginWindow(const TransitionEngine& e,bool eligible)noexcept {
 if(in_window){++totals.invalid;endWindow(false);}
 if(++generation==0){entries={};generation=1;}
 window={};window.windows=1;in_window=true;in_finish=false;
 sequence_identity=reinterpret_cast<std::uintptr_t>(e.sequence.data());genome_identity=reinterpret_cast<std::uintptr_t>(e.genome.data());sequence_size=e.sequence.size();genome_size=e.genome.size();
 supported=eligible&&e.read.mates.size()==1&&!match_run::enabled();if(!supported)++window.unsupported;
}
void FlankObserver::endWindow(bool complete)noexcept {
 if(!in_window){++totals.invalid;return;}
 window.failed_windows+=!complete;
 totals.add(window);window={};sequence_identity=genome_identity=0;sequence_size=genome_size=0;in_window=in_finish=supported=false;
}
bool FlankObserver::accepts(const TransitionEngine& e,const ExtensionKey& k)noexcept {
 if(!in_window||!in_finish)return false;
 if(!supported)return false;
 if(sequence_identity!=reinterpret_cast<std::uintptr_t>(e.sequence.data())||genome_identity!=reinterpret_cast<std::uintptr_t>(e.genome.data())||sequence_size!=e.sequence.size()||genome_size!=e.genome.size()||(k.step!=1&&k.step!=-1)||k.length>std::uint64_t(INT32_MAX)) {++window.unsupported;return false;}
 return true;
}
void FlankObserver::miss(const ExtensionKey& k,std::uint64_t n,std::uint64_t ns,unsigned stop)noexcept {
 ++window.misses;window.miss_ns+=ns;++window.calls;++window.timer_pairs;window.scan_positions+=n;window.zero_requested+=k.length==0;window.zero_scan+=n==0;window.short_scan+=n>0&&n<8;window.padding_stop+=stop==1;window.spacer_stop+=stop==2;window.budget_stop+=stop==3;
 // Open addressing checks the complete physical key. Generation scopes actual
 // sequence/reference ranges and read/window/config; context is deliberately separate.
 std::uint64_t hash=1469598103934665603ULL;
 for(auto x:{k.read,k.genome,k.length,std::uint64_t(k.step),std::uint64_t(k.forced)}){hash^=x;hash*=1099511628211ULL;}
 FlankEntry* found=nullptr;bool first=false;
 for(unsigned probe=0;probe<entries.size();++probe){auto& x=entries[(hash+probe)%entries.size()];
  if(x.generation!=generation){x={generation,k.read,k.genome,k.length,k.previous_length,k.previous_mismatches,0,0,k.step,k.forced};found=&x;first=true;break;}
  if(x.read==k.read&&x.genome==k.genome&&x.length==k.length&&x.step==k.step&&x.forced==k.forced){found=&x;break;}++window.collisions;
 }
 if(!found){++window.overflow;window.overflow_ns+=ns;window.overflow_positions+=n;return;} // Explicitly invalidates complete opportunity proof; no eviction.
 auto& x=*found;const auto overlap=std::min(n,x.kmax),added=n-overlap;window.overlap_positions+=overlap;window.new_positions+=added;window.key_max_positions+=added;
 unsigned bucket;
 if(n<8)bucket=ZeroShort;
 else if(first)bucket=First;
 else if(n>x.kmax)bucket=PartialNew;
 else if(k.previous_length!=x.first_length||k.previous_mismatches!=x.first_mismatches){bucket=FullDifferent;window.D_ns+=ns;}
 else bucket=FullSame;
 ++window.bucket[bucket].calls;window.bucket[bucket].positions+=n;window.bucket[bucket].ns+=ns;x.kmax=std::max(n,x.kmax);++x.visits;
}
FlankWindowScope::FlankWindowScope(const TransitionEngine& e,bool eligible)noexcept:observer_(activeFlank()){if(observer_)observer_->beginWindow(e,eligible);}
FlankWindowScope::~FlankWindowScope(){if(observer_)observer_->endWindow(complete_);}
FlankFinishScope::FlankFinishScope()noexcept:observer_(activeFlank()){if(observer_){old_=observer_->in_finish;observer_->in_finish=observer_->in_window;}}
FlankFinishScope::~FlankFinishScope(){if(observer_)observer_->in_finish=old_;}
FlankMiss::FlankMiss(FlankObserver* o,const TransitionEngine& e,const ExtensionKey& k)noexcept:observer(o&&o->accepts(e,k)?o:nullptr){if(observer)start=std::chrono::steady_clock::now();}
void FlankMiss::finish(const ExtensionKey& k)noexcept {if(observer){const auto end=std::chrono::steady_clock::now();const auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count();if(ns<0){++observer->window.invalid;return;}observer->miss(k,positions,std::uint64_t(ns),stop);}}
}
