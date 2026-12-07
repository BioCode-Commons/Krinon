#include "../../stitching/krinon_match_run.hpp"
#include "../../stitching/stitch_detail.hpp"
#include "../../stitching/krinon_stitch.hpp"
#include "../../reads/fastq_prepare.hpp"
#include <atomic>
#include <chrono>
#include <iostream>
#include <random>
#include <stdexcept>
#include <thread>
#if defined(__unix__)
#include <sys/mman.h>
#include <unistd.h>
#endif
using namespace krinon::star2711b;
using namespace krinon::star2711b::krinon_stitch;
namespace mr = krinon::star2711b::krinon_stitch::match_run;
namespace {
// Frozen native scalar scanner and bound helpers: independent of production
// run detection/eligibility. Keep the original arithmetic and branch order.
inline Extension legacyExtension(std::span<const BaseCode> sequence,
    std::span<const BaseCode> genome, const ExtensionKey& key,
    std::uint64_t maximum, double fraction) {
    Extension result;
    Score score = 0;
    std::uint64_t matches = 0, mismatches = 0;
    int traversed = 0;
    for (; traversed < static_cast<int>(key.length); ++traversed) {
        const auto displacement = key.step * traversed;
        const auto g = key.genome + displacement;
        if (g == absent || genome[g] == BaseCode::GenomePadding) {
            if (key.forced) result = {0, 0, maximum + 1, -999999999, true};
            break;
        }
        const auto base = sequence[key.read + displacement];
        if (base == BaseCode::MateSpacer) break;
        if (static_cast<unsigned>(base) > 3 || static_cast<unsigned>(genome[g]) > 3) continue;
        if (base == genome[g]) {
            ++matches;
            ++score;
            if (!key.forced && score > result.score &&
                mismatches + key.previous_mismatches <= std::min(
                    fraction * double(key.previous_length + traversed + 1), double(maximum)))
                result = {std::uint64_t(traversed + 1), matches, mismatches, score, true};
        } else {
            if (!key.forced && mismatches + key.previous_mismatches >= std::min(
                    fraction * double(key.previous_length + key.length), double(maximum))) break;
            ++mismatches;
            --score;
        }
    }
    if (key.forced && !result.performed && traversed > 0)
        result = {std::uint64_t(traversed), matches, mismatches, score, true};
    return result;
}
template<int step>
Score extensionPeak(std::span<const BaseCode> read, std::span<const BaseCode> genome,
    std::uint64_t read_start, std::uint64_t genome_start, std::uint64_t length, std::int64_t minimum_peak) {
    Score score = 0, best = 0;
    for (std::uint64_t i = 0; i < length; ++i) {
        const auto base = genome[genome_start + step * i];
        if (base == BaseCode::GenomePadding) break;
        const auto query = read[read_start + step * i];
        if (static_cast<unsigned>(base) < 4 && static_cast<unsigned>(query) < 4) {
            score += base == query ? 1 : -1;
            best = std::max(best, score);
        }
        // Even an all-match remainder cannot improve the aggregate endpoint.
        if (std::int64_t(score) + std::int64_t(length - i - 1) <= std::max<std::int64_t>(best, minimum_peak)) break;
    }
    return best;
}

// A finite-threshold singleton needs only a safe upper bound when it cannot
// reach the threshold. Otherwise return the exact flank peak as usual.
template<int step>
std::int64_t extensionPeakBelow(std::span<const BaseCode> read, std::span<const BaseCode> genome,
    std::uint64_t read_start, std::uint64_t genome_start, std::uint64_t length,
    std::int64_t minimum_peak) {
    std::int64_t score = 0, best = 0;
    for (std::uint64_t i = 0; i < length; ++i) {
        const auto base = genome[genome_start + step * i];
        if (base == BaseCode::GenomePadding) break;
        const auto query = read[read_start + step * i];
        if (static_cast<unsigned>(base) < 4 && static_cast<unsigned>(query) < 4) {
            score += base == query ? 1 : -1;
            best = std::max(best, score);
        }
        const auto upper = std::max(best, score + std::int64_t(length - i - 1));
        if (upper < minimum_peak) return upper;
        if (upper == best) break;
    }
    return best;
}


[[gnu::noinline]] Extension scalarExtension(std::span<const BaseCode> q, std::span<const BaseCode> g,
    const ExtensionKey& k, std::uint64_t maximum, double fraction) {
    return legacyExtension(q,g,k,maximum,fraction);
}
[[gnu::noinline]] Extension wordExtension(std::span<const BaseCode> q, std::span<const BaseCode> g,
    const ExtensionKey& k, std::uint64_t maximum, double fraction) {
    if (k.length < 9) return legacyExtension(q,g,k,maximum,fraction);
    return mr::extendWord(q,g,k,maximum,fraction);
}
template<int step, bool below, bool word>
[[gnu::noinline]] std::int64_t peak(std::span<const BaseCode> q, std::span<const BaseCode> g,
    std::uint64_t qs, std::uint64_t gs, std::uint64_t length, std::int64_t minimum) {
    if constexpr(word) if (length >= 9) return mr::peakWord<step,below>(q,g,qs,gs,length,minimum);
    if constexpr(below) return extensionPeakBelow<step>(q,g,qs,gs,length,minimum);
    else return extensionPeak<step>(q,g,qs,gs,length,minimum);
}
bool equal(const Extension& a, const Extension& b) {
    return a.length==b.length && a.matches==b.matches && a.mismatches==b.mismatches &&
           a.score==b.score && a.performed==b.performed;
}
std::uint64_t cases=0, star_cases=0, bound_cases=0;
void check(std::span<const BaseCode> q, std::span<const BaseCode> g, const ExtensionKey& k,
    std::uint64_t maximum, double fraction, bool star=true) {
    const auto expected=legacyExtension(q,g,k,maximum,fraction);
    const auto actual=wordExtension(q,g,k,maximum,fraction);
    if(!equal(expected,actual)) {
        std::cerr<<"extension case="<<cases<<" length="<<k.length<<" step="<<k.step<<" fraction="<<fraction
                 <<" expected="<<expected.length<<','<<expected.matches<<','<<expected.mismatches<<','<<expected.score<<','<<expected.performed
                 <<" actual="<<actual.length<<','<<actual.matches<<','<<actual.mismatches<<','<<actual.score<<','<<actual.performed<<'\n';
        throw std::runtime_error("word extension differs from frozen scalar");
    }
    ++cases;
    if(star && std::isfinite(fraction) && fraction>=0) {
        stitch_detail::Transcript transcript{};
        const bool done=stitch_detail::extendAlign(reinterpret_cast<const char*>(q.data()),
            reinterpret_cast<const char*>(g.data()), k.read,k.genome,k.step,k.step,
            k.length,k.previous_length,k.previous_mismatches,maximum,fraction,k.forced,&transcript);
        Extension oracle;
        if(done) oracle={transcript.extendL,transcript.nMatch,transcript.nMM,transcript.maxScore,true};
        if(!equal(expected,oracle)) throw std::runtime_error("native extension differs from independent STAR oracle");
        ++star_cases;
    }
}
void checkBound(std::span<const BaseCode> q, std::span<const BaseCode> g,
    const ExtensionKey& k, std::int64_t minimum) {
    const auto run=[&]<int step>() {
        if(peak<step,false,false>(q,g,k.read,k.genome,k.length,minimum)!=peak<step,false,true>(q,g,k.read,k.genome,k.length,minimum) ||
           peak<step,true,false>(q,g,k.read,k.genome,k.length,minimum)!=peak<step,true,true>(q,g,k.read,k.genome,k.length,minimum))
            throw std::runtime_error("bound numeric result differs from frozen scalar");
    };
    if(k.step==1) run.template operator()<1>(); else run.template operator()<-1>();
    bound_cases+=2;
}
void exhaustive() {
    std::mt19937_64 rng(518);
    const double fractions[]={0,-0.0,std::numeric_limits<double>::max(),.001,.03,.1,.3333333333333333,1,-.1,
        std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity()};
    for(int step:{1,-1}) for(unsigned phase=0;phase<8;++phase)
    for(unsigned n:{0,1,7,8,9,15,16,31,32,150,151,650}) for(unsigned pattern=0;pattern<13;++pattern) {
        std::vector<BaseCode> q(n+32,BaseCode::A),g(n+32,BaseCode::A);
        const std::uint64_t start=phase+8+(step==1?0:(n?n-1:0));
        for(unsigned i=0;i<n;++i) {
            const auto pos=start+step*std::uint64_t(i);
            q[pos]=g[pos]=BaseCode(rng()%4);
            if(pattern==1 && i==0) q[pos]=BaseCode((unsigned(g[pos])+1)%4);
            if(pattern==2 && i==n/2) q[pos]=BaseCode((unsigned(g[pos])+1)%4);
            if(pattern==3 && i==n-1) q[pos]=BaseCode((unsigned(g[pos])+1)%4);
            if(pattern==4 && i%3==0) q[pos]=BaseCode(4);
            if(pattern==5 && i%3==0) g[pos]=BaseCode(4);
            if(pattern==6 && i==n/2) g[pos]=BaseCode::GenomePadding;
            if(pattern==7 && i==n/2) q[pos]=BaseCode::MateSpacer;
            if(pattern==8) q[pos]=BaseCode(rng()%5);
            if(pattern==9 && i%3==1) q[pos]=BaseCode((unsigned(g[pos])+1)%4); // ties/recovery
            if(pattern==10 && i==0) g[pos]=BaseCode::GenomePadding;
            if(pattern==11 && i==n-1) g[pos]=BaseCode::GenomePadding;
            if(pattern==12) q[pos]=BaseCode(4);
        }
        for(bool forced:{false,true}) for(auto fraction:fractions) for(unsigned previous:{0,1,7}) {
            ExtensionKey k{start,start,n,previous*3,previous,step,forced};
            check(q,g,k,15,fraction);
        }
        ExtensionKey k{start,start,n,0,0,step,false};
        for(std::int64_t cutoff:{std::numeric_limits<std::int64_t>::min(),std::int64_t(-1),std::int64_t(0),std::int64_t(1),std::int64_t(n/2),std::int64_t(n),std::int64_t(n+1),std::numeric_limits<std::int64_t>::max()})
            checkBound(q,g,k,cutoff);
    }
    for(unsigned t=0;t<20000;++t) {
        const unsigned n=rng()%651;
        const int step=rng()%2?1:-1;
        std::vector<BaseCode> q(n+16,BaseCode::A),g(n+16,BaseCode::A);
        for(unsigned i=0;i<n+16;++i) {g[i]=BaseCode(rng()%6);q[i]=BaseCode(rng()%12);}
        const unsigned start=step==1?8:8+(n?n-1:0);
        ExtensionKey k{start,start,n,rng()%32,rng()%16,step,bool(rng()%2)};
        check(q,g,k,rng()%32,double(rng()%101)/100);
        checkBound(q,g,k,std::int64_t(rng()%700)-25);
    }
}
void allByteCodes() {
    std::vector<BaseCode> q(32,BaseCode::A),g(32,BaseCode::A);
    for(int step:{1,-1}) for(unsigned position:{0,7,8,15})
    for(unsigned query=0;query<256;++query) for(unsigned genome=0;genome<256;++genome) {
        const auto index=step==1?position:15-position;
        q[index]=BaseCode(query);g[index]=BaseCode(genome);
        ExtensionKey key{step==1?0U:15U,step==1?0U:15U,16,0,0,step,false};
        check(q,g,key,10,.25,false);checkBound(q,g,key,0);
        q[index]=g[index]=BaseCode::A;
    }
}

void fallback() {
    std::vector<BaseCode> q(80,BaseCode::A),g(80,BaseCode::A);
    const auto max=std::numeric_limits<std::uint64_t>::max();
    for(int step:{-1,0,1,2}) for(bool forced:{false,true}) {
        for(auto previous:{max,max-5,max-16,std::uint64_t(1)<<53})
            check(q,g,{32,32,16,previous,previous,step,forced},max,.25,false);
        check(q,g,{32,32,16,10,0,step,forced},0,0,false);
    }
    // The old int(length) conversion yields no iterations on this platform;
    // do not ask STAR to form pointers for sentinel/exceptional native inputs.
    for(auto n:{std::uint64_t(std::numeric_limits<int>::max())+1,max})
        check(q,g,{max,max,n,0,0,1,true},1,.1,false);
    check(q,g,{max,max,0,0,0,-1,true},1,.1,false);
    checkBound(q,g,{max,max,0,0,0,-1,false},std::numeric_limits<std::int64_t>::max());
    for(bool forced:{false,true}) check(q,g,{0,max,16,0,0,1,forced},max,.1,false);
    // Short declared spans with a valid early padding exit: never speculate
    // across their end merely because the nominal extension is long.
    g[0]=BaseCode::GenomePadding;
    check(std::span<const BaseCode>{},std::span<const BaseCode>(g.data(),1),{0,0,650,0,0,1,true},1,.1,false);
}
void guards() {
#if defined(__unix__)
    const auto page=std::size_t(sysconf(_SC_PAGESIZE));
    auto allocate=[&]() {
        auto* p=static_cast<BaseCode*>(mmap(nullptr,3*page,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0));
        if(p==MAP_FAILED || mprotect(p+page,page,PROT_READ|PROT_WRITE)) throw std::runtime_error("guard allocation failed");
        std::fill(p+page,p+2*page,BaseCode::A);return p;
    };
    auto* q=allocate();auto* g=allocate();
    for(int step:{1,-1}) for(unsigned n:{0,1,7,8,9,15,16,31,32,150,151,650}) {
        auto qs=std::span<const BaseCode>(q+page,page), gs=std::span<const BaseCode>(g+page,page);
        const auto start=step==1?page-n:(n?n-1:0);
        ExtensionKey k{start,start,n,0,0,step,false};
        check(qs,gs,k,10,.1,n!=0);checkBound(qs,gs,k,0);
    }
    // Deliberately readable genome padding but PROT_NONE query. Even spans
    // claiming a longer region must not trigger a query load past that stop.
    g[page]=BaseCode::GenomePadding;
    check({q,16},{g+page,16},{0,0,16,0,0,1,true},1,.1,false);
    checkBound({q,16},{g+page,16},{0,0,16,0,0,1,false},0);
    // Padding inside the first eligible word block stops before an inaccessible
    // query byte. The genome range remains fully readable; declared query
    // span includes PROT_NONE so only branch-order-correct access can pass.
    std::fill(g+page,g+2*page,BaseCode::A);
    for(unsigned tail=2;tail<8;++tail) {
        g[page+8+tail-1]=BaseCode::GenomePadding;
        ExtensionKey k{page-tail+1,8,16,0,0,1,true};
        check({q+page,page+16},{g+page,page},k,1,.1,false);
        checkBound({q+page,page+16},{g+page,page},k,0);
        g[page+8+tail-1]=BaseCode::A;
    }
    munmap(q,3*page);munmap(g,3*page);
#endif
}
void cacheAndThreads() {
    auto bases=std::make_shared<std::vector<BaseCode>>(4096,BaseCode::A);
    auto storage=std::make_shared<GenomeStorage>();
    storage->metadata={{{ChromosomeId{0},"chr",GenomeOffset{0},4000}},GenomeOffset{4096},"match-run-test"};
    storage->sequence_storage=bases;storage->forward=*bases;
    auto reference=std::make_shared<GenomeReferenceData>(storage,std::vector<SjdbEntry>{},std::vector<BaseCode>{},16);
    auto prepared=prepareSingleFastq("@se",std::string(151,'A'),std::string(151,'I'),0);
    const auto read=prepared.mapping.view();
    Settings settings{};settings.common.outFilterMismatchNoverLmax=.3;
    AlignmentWindow window{};
    std::atomic<bool> valid{true};
    const auto worker=[&] {
        HistoryPool histories;ExtensionCache extensions;TransitionCache transitions;
        for(unsigned reuse=0;reuse<30;++reuse) {
            histories.reset();extensions.reset();transitions.reset();
            TransitionEngine engine(*reference,read,window,settings,histories,extensions,transitions);
            for(unsigned n:{0,1,7,8,9,32,150,151}) {
                ExtensionKey k{0,100,n,0,0,1,false};
                auto a=engine.extend(k);auto b=engine.extend(k);
                if(!equal(a,b)||!equal(a,legacyExtension(engine.sequence,engine.genome,k,read.budget.mismatch_limit,.3))) valid=false;
            }
        }
        if(extensions.hits!=240 || extensions.misses!=240) valid=false;
    };
    std::vector<std::thread> threads;for(unsigned i=0;i<4;++i) threads.emplace_back(worker);
    for(auto& t:threads)t.join();
    if(!valid)throw std::runtime_error("cache/workspace reuse/concurrency differs");
}
std::uint64_t digest(const Extension& x) {return x.length+3*x.matches+7*x.mismatches+std::uint64_t(x.score)+11*x.performed;}
void benchmark() {
    std::cout<<"Complete cache-miss extension scanner (including configured length gate; excluding cache hash/slot) / complete bound helpers; ns per call, checksum. Hot-cache inputs; no wall-time prediction.\n";
    for(int step:{1,-1}) for(unsigned n:{1,7,8,9,16,32,151,650}) for(unsigned pattern=0;pattern<5;++pattern) {
        std::vector<BaseCode> q(n+16,BaseCode::A),g(n+16,BaseCode::A);
        std::mt19937_64 rng(45);
        for(unsigned i=0;i<n;++i) {
            if(pattern==1 && i%5==0) q[8+i]=BaseCode::C;
            if(pattern==2) q[8+i]=BaseCode(rng()%4);
            if(pattern==3 && i%3==0) q[8+i]=BaseCode(4);
            if(pattern==4 && i%17==16) q[8+i]=BaseCode::C;
        }
        ExtensionKey k{step==1?8:8+n-1,step==1?8:8+n-1,n,30,0,step,false};
        const auto measure=[&](auto fn) {
            constexpr unsigned reps=30000;std::uint64_t sum=0;
            const auto begin=std::chrono::steady_clock::now();
            for(unsigned i=0;i<reps;++i) {
                asm volatile("" ::: "memory");
                sum+=fn(i);
            }
            return std::pair{std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-begin).count()/reps,sum};
        };
        const auto se=measure([&](unsigned i){return digest(scalarExtension(q,g,k,20,.1+double(i&1)*.01));});
        const auto we=measure([&](unsigned i){return digest(wordExtension(q,g,k,20,.1+double(i&1)*.01));});
        const auto b=[&]<int direction,bool below,bool word>() {
            return measure([&](unsigned i){return peak<direction,below,word>(q,g,k.read,k.genome,n,std::int64_t(i&1));});
        };
        const auto report=[&]<int direction>() {
            const auto sp=b.template operator()<direction,false,false>(),wp=b.template operator()<direction,false,true>();
            const auto sb=b.template operator()<direction,true,false>(),wb=b.template operator()<direction,true,true>();
            if(se.second!=we.second||sp.second!=wp.second||sb.second!=wb.second)throw std::runtime_error("benchmark checksum differs");
            std::cout<<"n="<<n<<" step="<<step<<" pattern="<<pattern<<" extend="<<se.first<<','<<we.first<<" peak="<<sp.first<<','<<wp.first<<" below="<<sb.first<<','<<wb.first<<" sums="<<se.second<<','<<sp.second<<','<<sb.second<<'\n';
        };
        if(step==1)report.template operator()<1>();else report.template operator()<-1>();
        if(n>=9 && (pattern==0 || pattern==2 || pattern==3)) {
            const auto high=[&]<int direction>() {
                for(const auto cutoff:{std::int64_t(n)-1,std::int64_t(n)+1}) {
                    const auto sp=measure([&](unsigned){return peak<direction,false,false>(q,g,k.read,k.genome,n,cutoff);});
                    const auto wp=measure([&](unsigned){return peak<direction,false,true>(q,g,k.read,k.genome,n,cutoff);});
                    const auto sb=measure([&](unsigned){return peak<direction,true,false>(q,g,k.read,k.genome,n,cutoff);});
                    const auto wb=measure([&](unsigned){return peak<direction,true,true>(q,g,k.read,k.genome,n,cutoff);});
                    if(sp.second!=wp.second||sb.second!=wb.second)throw std::runtime_error("early-stop benchmark checksum differs");
                    std::cout<<"early n="<<n<<" step="<<step<<" pattern="<<pattern<<" cutoff="<<cutoff<<" peak="<<sp.first<<','<<wp.first<<" below="<<sb.first<<','<<wb.first<<" sums="<<sp.second<<','<<sb.second<<'\n';
                }
            };
            if(step==1)high.template operator()<1>();else high.template operator()<-1>();
        }
    }
}
} // namespace
int main(int argc,char** argv) {
    try {
        for(const auto name:{"scalar","word"}) if(std::holds_alternative<Failure>(mr::resolveMode(name)))throw std::runtime_error("valid selection rejected");
        for(const auto name:{"","auto","WORD","invalid"}) if(!std::holds_alternative<Failure>(mr::resolveMode(name)))throw std::runtime_error("invalid selection accepted");
        if(argc>1 && std::string_view(argv[1])=="--factory-selection") {
            const auto result=makeKrinonSingleStitcher({});
            return std::holds_alternative<Failure>(result)?1:0;
        }
        if(std::holds_alternative<Failure>(mr::initialize()))return 1;
        if(argc>1 && std::string_view(argv[1])=="--selection") return 0;
        if(argc>1 && std::string_view(argv[1])=="--benchmark") {benchmark();return 0;}
        exhaustive();allByteCodes();fallback();guards();cacheAndThreads();
        std::cout<<"extension_cases="<<cases<<" independent_STAR_cases="<<star_cases<<" exact_bound_cases="<<bound_cases<<"; guard/cache/reuse/concurrency passed\n";
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
