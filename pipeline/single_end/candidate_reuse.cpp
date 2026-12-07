#include "candidate_reuse.hpp"
#include "../../seed_search/sa_delivery.hpp"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <sys/mman.h>
namespace krinon::star2711b {
namespace {
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
constexpr unsigned segment_count=128, lock_count=4096;
constexpr std::uint64_t segment_reads=8'000'000;
enum Count { Reads,Hit,EmptyMiss,FullMiss,KeyOversize,ValueOversize,Diagnostics,Failed,BudgetBypass,Collision,Eviction,Inserted,CountSize };
const char* count_names[]={"reads","hit","empty_slot_miss","full_set_miss","key_oversized","value_oversized","diagnostics","failure","budget_bypass","hash_collision","eviction","inserted"};
enum Timing { Key,Lookup,LockWait,Restore,Insert,Fresh,Verify,Wrapper,TimingSize };
const char* timing_names[]={"key_seconds","lookup_seconds_including_wait","lock_wait_seconds_subset","restore_seconds","encode_insert_seconds_including_wait","fresh_seconds","verification_seconds","wrapper_total_seconds"};
struct Summary {
 std::array<std::uint64_t,CountSize> count{};std::array<double,TimingSize> seconds{};std::array<double,CountSize> fresh_by_category{};
 void add(const Summary& s){for(unsigned i=0;i<CountSize;++i){count[i]+=s.count[i];fresh_by_category[i]+=s.fresh_by_category[i];}for(unsigned i=0;i<TimingSize;++i)seconds[i]+=s.seconds[i];}
};
struct alignas(64) Slot {std::uint64_t hash;std::uint16_t key_size,value_size;std::uint32_t reserved;reuse_detail::Bytes payload;};
static_assert(sizeof(Slot)==2048);
std::uint64_t hashKey(std::span<const std::byte> b){std::uint64_t h=14695981039346656037ULL;for(auto c:b){h^=std::to_integer<unsigned char>(c);h*=1099511628211ULL;}h^=h>>32;h*=0xd6e8feb86659fd93ULL;h^=h>>32;return h;}
Failure error(std::string m,std::optional<FragmentId> f={}){return {ErrorKind::Internal,Stage::Stitch,f,1,std::move(m)};}
void printSummary(std::ostream& o,const Summary& s){o<<'{';for(unsigned i=0;i<CountSize;++i){if(i)o<<',';o<<'"'<<count_names[i]<<"\":"<<s.count[i];}for(unsigned i=0;i<TimingSize;++i)o<<",\""<<timing_names[i]<<"\":"<<s.seconds[i];o<<",\"fresh_seconds_by_category\":{";for(unsigned i=0;i<CountSize;++i){if(i)o<<',';o<<'"'<<count_names[i]<<"\":"<<s.fresh_by_category[i];}o<<"}}";}
}
struct CandidateReuseMapper::Impl {
 std::shared_ptr<const ISingleCandidateMapper> inner;CandidateReuseConfig config;
 Slot* slots=nullptr;std::size_t groups,bytes;std::unique_ptr<std::uint8_t[]> next;
 mutable std::array<std::mutex,lock_count> locks;
 mutable std::mutex owner_mutex;mutable bool budget_bound=false;mutable WorkspaceBudget budget{};
 mutable std::array<Summary,segment_count> summary{};mutable unsigned workspaces=0,peak_workspaces=0;
 mutable bool mismatch_saved=false;double init_seconds=0;
 struct Workspace final:StageWorkspace {
  Impl& owner;std::unique_ptr<StageWorkspace> inner;bool eligible;reuse_detail::Bytes key,value;
  std::array<Summary,segment_count> summary{};
  WorkspaceIdentity id{"exact-candidate-reuse-v1",1,"instance-owned"};
  Workspace(Impl& o,std::unique_ptr<StageWorkspace> w,bool e):owner(o),inner(std::move(w)),eligible(e){}
  ~Workspace() override {std::lock_guard lock(owner.owner_mutex);for(unsigned i=0;i<segment_count;++i)owner.summary[i].add(summary[i]);--owner.workspaces;}
  const WorkspaceIdentity& identity()const noexcept override{return id;}
  void reset()noexcept override{inner->reset();}
 };
 Impl(std::shared_ptr<const ISingleCandidateMapper> m,CandidateReuseConfig c):inner(std::move(m)),config(std::move(c)),groups(config.slots/4),bytes(config.slots*sizeof(Slot)){
  if(!inner||config.mode==CandidateReuseMode::Off||config.slots<4||config.slots>(1U<<20)||(config.slots&(config.slots-1)))throw std::invalid_argument("invalid bounded candidate reuse configuration");
  const auto started=Clock::now();next=std::make_unique<std::uint8_t[]>(groups);
  void* memory=mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);if(memory==MAP_FAILED)throw std::bad_alloc();
  slots=static_cast<Slot*>(memory);std::memset(slots,0,bytes);init_seconds=elapsed(started);
  // Bound all fixed metadata and worst supported 256 worker buffers below 2.2e9.
  if(bytes+groups+sizeof(Impl)+256*sizeof(Workspace)>2'200'000'000ULL)throw std::runtime_error("candidate table accounting exceeds fixed budget");
  std::clog<<"candidate_reuse slots="<<config.slots<<" slot_bytes="<<sizeof(Slot)<<" table_bytes="<<bytes<<" metadata_bytes="<<groups+sizeof(Impl)<<" worker_bytes="<<sizeof(Workspace)<<" init_seconds="<<init_seconds<<'\n';
 }
 ~Impl(){if(slots)munmap(slots,bytes);}
 void mismatch(const SingleMappingRead& read,const Workspace& w,std::size_t key_size,std::size_t value_size,const CandidateSet& fresh)const{
  std::lock_guard lock(owner_mutex);if(mismatch_saved)return;mismatch_saved=true;
  if(config.mismatch_file.empty())return;
  std::ofstream out(config.mismatch_file,std::ios::out|std::ios::trunc);
  out<<"fragment "<<read.view().fragment.file_group<<' '<<read.view().fragment.ordinal<<"\nkey ";
  auto hex=[&](auto b){for(auto v:b)out<<std::hex<<std::setw(2)<<std::setfill('0')<<std::to_integer<unsigned>(v);out<<std::dec<<'\n';};
  hex(std::span(w.key).first(key_size));out<<"cached_value ";hex(std::span(w.value).first(value_size));
  reuse_detail::Bytes value;const auto n=reuse_detail::encodeCandidates(fresh,value);out<<"fresh_candidates "<<fresh.candidates.size()<<" fresh_windows "<<fresh.windows.size()<<" fresh_value_bytes "<<n<<"\nfresh_value ";hex(std::span(value).first(n));
 }
 template<bool Shadow> Status map(const SingleMappingRead& read,Workspace& w,CandidateSet& out)const{
  auto& s=w.summary[std::min<std::uint64_t>(read.view().fragment.ordinal/segment_reads,segment_count-1)];++s.count[Reads];
  struct WholeTimer {Summary& summary;Clock::time_point started{};WholeTimer(Summary& s):summary(s){if constexpr(Shadow)started=Clock::now();}~WholeTimer(){if constexpr(Shadow)summary.seconds[Wrapper]+=elapsed(started);}} whole(s);
  Clock::time_point t{};if constexpr(Shadow)t=Clock::now();
  const auto key_size=w.eligible?reuse_detail::encodeKey(read.view(),w.key):0;
  const auto hash=key_size?(hashKey(std::span(w.key).first(key_size))&config.hash_mask):0;
  if constexpr(Shadow)s.seconds[Key]+=elapsed(t);
  Count category=w.eligible?KeyOversize:BudgetBypass;std::size_t value_size=0;const auto group=hash&(groups-1);
  if(key_size){
   if constexpr(Shadow)t=Clock::now();
   {std::unique_lock lock(locks[group%lock_count]);if constexpr(Shadow)s.seconds[LockWait]+=elapsed(t);
    bool empty=false;for(unsigned i=0;i<4;++i){const auto& slot=slots[4*group+i];if(!slot.key_size){empty=true;continue;}
     if(slot.hash==hash){if(slot.key_size==key_size&&!std::memcmp(slot.payload.data(),w.key.data(),key_size)){value_size=slot.value_size;std::memcpy(w.value.data(),slot.payload.data()+key_size,value_size);break;}++s.count[Collision];}}
    category=value_size?Hit:(empty?EmptyMiss:FullMiss);
   }
   if constexpr(Shadow)s.seconds[Lookup]+=elapsed(t);
  }
  ++s.count[category];
  CandidateSet restored;
  if(value_size){if constexpr(Shadow)t=Clock::now();
   const bool decoded=reuse_detail::decodeCandidates(std::span(w.value).first(value_size),Shadow?restored:out);
   if constexpr(Shadow)s.seconds[Restore]+=elapsed(t);
   if(!decoded)return error("candidate cache decode failed",read.view().fragment);
   if constexpr(!Shadow)return std::monostate{};
  }
  if constexpr(Shadow)t=Clock::now();
  auto status=inner->mapSingle(read,*w.inner,out);
  double fresh_seconds=0;if constexpr(Shadow){fresh_seconds=elapsed(t);s.seconds[Fresh]+=fresh_seconds;}
  if(std::holds_alternative<Failure>(status)){
   ++s.count[Failed];if constexpr(Shadow)s.fresh_by_category[Failed]+=fresh_seconds;
   if(value_size){mismatch(read,w,key_size,value_size,out);return error("candidate shadow hit/fresh Failure mismatch",read.view().fragment);}return status;
  }
  if constexpr(Shadow){if(value_size){t=Clock::now();const bool same=reuse_detail::equalCandidates(restored,out);restored=CandidateSet{};s.seconds[Verify]+=elapsed(t);s.fresh_by_category[Hit]+=fresh_seconds;
    if(!same){mismatch(read,w,key_size,value_size,out);return error("candidate shadow full-field mismatch",read.view().fragment);}return status;}}
  if(!out.markers.diagnostics.empty()){++s.count[Diagnostics];if constexpr(Shadow)s.fresh_by_category[Diagnostics]+=fresh_seconds;return status;}
  if(!key_size){if constexpr(Shadow)s.fresh_by_category[category]+=fresh_seconds;return status;}
  if constexpr(Shadow)t=Clock::now();
  value_size=reuse_detail::encodeCandidates(out,std::span(w.value).first(reuse_detail::payload_bytes-key_size));
  if(!value_size){++s.count[ValueOversize];if constexpr(Shadow){s.seconds[Insert]+=elapsed(t);s.fresh_by_category[ValueOversize]+=fresh_seconds;}return status;}
  Clock::time_point wait{};if constexpr(Shadow)wait=Clock::now();
  {std::unique_lock lock(locks[group%lock_count]);if constexpr(Shadow)s.seconds[LockWait]+=elapsed(wait);
   Slot* target=nullptr;bool existing=false;
   for(unsigned i=0;i<4;++i){auto& slot=slots[4*group+i];if(!slot.key_size&&!target)target=&slot;
    if(slot.key_size==key_size&&slot.hash==hash&&!std::memcmp(slot.payload.data(),w.key.data(),key_size)){existing=true;break;}}
   if(!existing){if(!target){target=&slots[4*group+next[group]];next[group]=(next[group]+1)%4;++s.count[Eviction];}
    target->hash=hash;target->key_size=key_size;target->value_size=value_size;
    std::memcpy(target->payload.data(),w.key.data(),key_size);std::memcpy(target->payload.data()+key_size,w.value.data(),value_size);++s.count[Inserted];}
  }
  if constexpr(Shadow){s.seconds[Insert]+=elapsed(t);s.fresh_by_category[category]+=fresh_seconds;}
  return status;
 }
};
CandidateReuseMapper::CandidateReuseMapper(std::shared_ptr<const ISingleCandidateMapper> m,CandidateReuseConfig c):impl_(std::make_unique<Impl>(std::move(m),std::move(c))){}
CandidateReuseMapper::~CandidateReuseMapper()=default;
std::string_view CandidateReuseMapper::backendId()const noexcept{return "exact-candidate-reuse-v1";}
Result<std::unique_ptr<StageWorkspace>> CandidateReuseMapper::createWorkspace(const WorkspaceBudget& budget)const{
 auto inner=impl_->inner->createWorkspace(budget);if(auto* f=std::get_if<Failure>(&inner))return *f;
 std::lock_guard lock(impl_->owner_mutex);
 if(impl_->workspaces>=256)return Failure{ErrorKind::Capacity,Stage::Plan,{},1,"candidate reuse supports at most 256 active workspaces"};
 if(!impl_->budget_bound){impl_->budget=budget;impl_->budget_bound=true;}
 const bool eligible=budget.scratch_bytes_max==impl_->budget.scratch_bytes_max&&budget.hit_page_size==impl_->budget.hit_page_size;
 auto result=std::make_unique<Impl::Workspace>(*impl_,std::get<std::unique_ptr<StageWorkspace>>(std::move(inner)),eligible);
 ++impl_->workspaces;impl_->peak_workspaces=std::max(impl_->peak_workspaces,impl_->workspaces);
 return std::unique_ptr<StageWorkspace>(std::move(result));
}
Status CandidateReuseMapper::mapSingle(const SingleMappingRead& r,StageWorkspace& w,CandidateSet& out)const{
 auto* actual=dynamic_cast<Impl::Workspace*>(&w);if(!actual||&actual->owner!=impl_.get())return error("candidate reuse workspace belongs to a different binding",r.view().fragment);
 return impl_->config.mode==CandidateReuseMode::Shadow?impl_->map<true>(r,*actual,out):impl_->map<false>(r,*actual,out);
}
void CandidateReuseMapper::writeReport(std::ostream& o)const{
 std::lock_guard lock(impl_->owner_mutex);Summary total;for(const auto& s:impl_->summary)total.add(s);
 o<<std::setprecision(17)<<"{\"mode\":\""<<(impl_->config.mode==CandidateReuseMode::Shadow?"shadow":"on")<<"\",\"slots\":"<<impl_->config.slots<<",\"table_bytes\":"<<impl_->bytes<<",\"metadata_bytes\":"<<impl_->groups+sizeof(Impl)<<",\"worker_bytes\":"<<sizeof(Impl::Workspace)<<",\"peak_workspaces\":"<<impl_->peak_workspaces<<",\"init_seconds\":"<<impl_->init_seconds<<",\"active_workspaces\":"<<impl_->workspaces<<",\"mismatch\":"<<(impl_->mismatch_saved?"true":"false")<<",\"total\":";printSummary(o,total);
 o<<",\"segments\":[";bool first=true;for(unsigned i=0;i<segment_count;++i)if(impl_->summary[i].count[Reads]){if(!first)o<<',';first=false;o<<"{\"ordinal_begin\":"<<i*segment_reads<<",\"ordinal_end_exclusive\":"<<(i+1)*segment_reads<<",\"summary\":";printSummary(o,impl_->summary[i]);o<<'}';}o<<"]}\n";
}
CandidateReuseMode candidateReuseModeFromEnvironment(){const char* setting=std::getenv("KRINON_CANDIDATE_REUSE");const std::string_view value=setting?setting:"off";
 if(value=="off")return CandidateReuseMode::Off;if(value=="shadow")return CandidateReuseMode::Shadow;if(value=="on")return CandidateReuseMode::On;throw std::invalid_argument("KRINON_CANDIDATE_REUSE must be off, shadow or on");}
Result<std::shared_ptr<const ISingleCandidateMapper>> bindCandidateReuse(std::shared_ptr<const ISingleCandidateMapper> mapper,const ISeedFinder& finder,std::string_view window,std::string_view stitch,bool profile,CandidateReuseMode mode,const std::filesystem::path& mismatch){
 if(mode==CandidateReuseMode::Off)return mapper;
 const auto setting=[](const char* key,const char* wanted){const auto* value=std::getenv(key);return value&&std::string_view(value)==wanted;};
 if(!setting("KRINON_INDEX_ANON_HUGE","1")||std::getenv("LD_PRELOAD")||profile||window!="krinon"||stitch!="krinon"||!isPacked3SuffixSeedFinder(finder)||!setting("KRINON_SEED_LOOKUP","legacy")||!setting("KRINON_SEED_GENOME","packed3")||!setting("KRINON_PACKED_PACKER","bmi2")||!setting("KRINON_WINDOW_IMPL","legacy")||!setting("KRINON_MATCH_RUN","scalar")||!setting("KRINON_SPLICE_SCAN","avx2"))
 return Failure{ErrorKind::Config,Stage::Plan,{},1,"candidate reuse requires actual packed3 and explicit audited native SE configuration; stage profiler bypass is unsupported"};
 return std::shared_ptr<const ISingleCandidateMapper>(std::make_shared<CandidateReuseMapper>(std::move(mapper),CandidateReuseConfig{mode,1U<<20,UINT64_MAX,mismatch}));
}
} // namespace krinon::star2711b
