#include "../../stitching/krinon_splice_scan.hpp"
#include "../../stitching/krinon_state.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
#if defined(__unix__)
#include <sys/mman.h>
#include <unistd.h>
#endif

using namespace krinon::star2711b;
namespace ss = krinon_stitch::splice_scan;
namespace {
// Independent legacy oracle: explicit six cases, no production motif helper,
// vector arithmetic, bounds eligibility or dispatch shared with the kernel.
int motif(BaseCode a, BaseCode b, BaseCode c, BaseCode d) {
    const auto eq = [&](int aa, int bb, int cc, int dd) {
        return int(a)==aa && int(b)==bb && int(c)==cc && int(d)==dd;
    };
    if (eq(2,3,0,2)) return 1;
    if (eq(1,3,0,1)) return 2;
    if (eq(2,1,0,2)) return 3;
    if (eq(1,3,2,1)) return 4;
    if (eq(0,3,0,1)) return 5;
    if (eq(2,3,0,3)) return 6;
    return 0;
}
#if defined(__GNUC__)
__attribute__((noinline))
#endif
ss::Output oracle(const ss::Input& in) {
    ss::Output out;
    int scan=in.begin, displacement=0;
    const auto r=[&](int s){return in.read[in.read_start+s];};
    const auto d=[&](int s){return in.genome[in.donor_start+s];};
    const auto a=[&](int s){return in.genome[in.acceptor_start+s];};
    do {
        displacement += (r(scan)==d(scan) && r(scan)!=a(scan));
        displacement -= (r(scan)!=d(scan) && r(scan)==a(scan));
        int code=-1;
        Score penalty=0;
        if(in.intron) {
            code=motif(d(scan+1),d(scan+2),a(scan-1),a(scan));
            penalty=code==0 ? in.noncanonical : code<=2 ? 0 : code<=4 ? in.gcag : in.atac;
        }
        const auto candidate=displacement+penalty;
        if(candidate>out.best) {out.best=candidate;out.split=scan;out.motif=code;out.selected_penalty=penalty;}
        ++scan;
    } while(scan<in.end);
    return out;
}
// Benchmark-only copy of the original loop, including its existing motif table.
inline ss::Output originalLoop(const ss::Input& in) {
    ss::Output out;
    int scan=in.begin, displacement=0;
    const auto r=[&](int s){return in.read[in.read_start+s];};
    const auto d=[&](int s){return in.genome[in.donor_start+s];};
    const auto a=[&](int s){return in.genome[in.acceptor_start+s];};
    do {
        displacement += (r(scan)==d(scan) && r(scan)!=a(scan));
        displacement -= (r(scan)!=d(scan) && r(scan)==a(scan));
        int code=-1;
        Score penalty=0;
        if(in.intron) {
            code=krinon_stitch::spliceMotif(d(scan+1),d(scan+2),a(scan-1),a(scan));
            penalty=code==0 ? in.noncanonical : code<=2 ? 0 : code<=4 ? in.gcag : in.atac;
        }
        const auto candidate=displacement+penalty;
        if(candidate>out.best) {out.best=candidate;out.split=scan;out.motif=code;out.selected_penalty=penalty;}
        ++scan;
    } while(scan<in.end);
    return out;
}
std::size_t cases=0;
void check(const ss::Input& in) {
    const auto expected=oracle(in), scalar=ss::scanScalar(in), avx2=ss::scanAvx2(in);
    if(expected!=scalar || expected!=avx2) {
        std::cerr << "case " << cases << " begin=" << in.begin << " end=" << in.end
                  << " intron=" << in.intron << " penalties=" << in.noncanonical << ',' << in.gcag << ',' << in.atac
                  << " expected=" << expected.best << ',' << expected.split << ',' << expected.motif << ',' << expected.selected_penalty
                  << " scalar=" << scalar.best << ',' << scalar.split << ',' << scalar.motif << ',' << scalar.selected_penalty
                  << " avx2=" << avx2.best << ',' << avx2.split << ',' << avx2.motif << ',' << avx2.selected_penalty << '\n';
        throw std::runtime_error("splice scan differs from independent oracle");
    }
    ++cases;
}
struct Fixture {
    std::vector<BaseCode> read, genome;
    ss::Input input;
    Fixture(int n,int start=0):read(n+160,BaseCode(4)),genome(2*n+512,BaseCode(4)),
        input{read,genome,64,64,std::uint64_t(n+320),start,start+n,true,-8,-4,-8} {}
};
void selection() {
    for(bool available:{false,true}) {
        for(const auto requested:{"scalar","auto","avx2","","AVX2","junk"}) {
            const auto mode=ss::resolveMode(requested,available);
            const bool valid=std::string_view(requested)=="scalar" || std::string_view(requested)=="auto" ||
                (std::string_view(requested)=="avx2" && available);
            if(valid!=std::holds_alternative<ss::Mode>(mode)) throw std::runtime_error("selection acceptance");
            if(valid && std::get<ss::Mode>(mode)!=((std::string_view(requested)!="scalar" && available)?ss::Mode::Avx2:ss::Mode::Scalar))
                throw std::runtime_error("selection actual mode");
            if(!valid && std::get<Failure>(mode).kind!=ErrorKind::Config) throw std::runtime_error("selection error kind");
        }
    }
}
void randomAndEdges() {
    std::mt19937 rng(1729);
    constexpr std::array<unsigned,7> alphabet{0,1,2,3,4,5,11};
    constexpr std::array<std::array<Score,3>,10> penalties{{{-8,-4,-8},{0,0,0},{9,-5,11},{-32735,32734,32735},
        {-32768,32767,0},{-1000000,-1000000,-1000000},{-999999,-999999,-999999},
        {-999998,-999998,-999998},{-2000000000,2000000000,17},{42,18,-41}}};
    for(const int n:{1,15,16,17,31,32,33,150,151,650,32767,32768}) {
        for(const int start:{-33,-1,0,17}) {
            Fixture f(n,start);
            for(int trial=0;trial<(n>650?3:40);++trial) {
                for(auto& b:f.read) b=BaseCode(trial%2 ? rng()%256 : alphabet[rng()%alphabet.size()]);
                for(auto& b:f.genome) b=BaseCode(trial%2 ? rng()%256 : alphabet[rng()%alphabet.size()]);
                for(bool intron:{false,true}) for(const auto& p:penalties) {
                    f.input.intron=intron;f.input.noncanonical=p[0];f.input.gcag=p[1];f.input.atac=p[2];check(f.input);
                }
            }
        }
    }
    // Legacy do/while visits once even for equal/reversed endpoints.
    Fixture once(1);once.input.end=once.input.begin;check(once.input);once.input.end=-5;check(once.input);
    // The initial sentinel must survive an entire scan without improvement.
    Fixture sentinel(33);sentinel.input.noncanonical=-1000000;
    check(sentinel.input);
    if(ss::scanAvx2(sentinel.input)!=ss::Output{}) throw std::runtime_error("sentinel changed");
    // Equal noncanonical bytes are real equality matches in displacement.
    for(unsigned byte:{4u,5u,11u,255u}) {
        Fixture f(33);f.input.intron=false;
        std::fill(f.read.begin(),f.read.end(),BaseCode(byte));
        std::fill(f.genome.begin(),f.genome.end(),BaseCode(byte));
        for(int i=0;i<33;++i) f.genome[f.input.acceptor_start+i]=BaseCode(0);
        check(f.input);
        if(ss::scanAvx2(f.input).best!=33) throw std::runtime_error("noncanonical equality filtered");
    }
    // First maximum wins, including ties at 15/16 and 31/32, and across blocks.
    for(int first:{0,7,15,16,31,32}) {
        Fixture f(65);f.input.intron=false;
        f.genome[f.input.acceptor_start+first]=BaseCode(0);
        check(f.input);
        if(ss::scanAvx2(f.input).split!=first) throw std::runtime_error("earliest tie lost");
    }
    for(int n:{16,32,33}) {
        Fixture f(n);check(f.input);
        if(ss::scanAvx2(f.input).split!=0) throw std::runtime_error("all-tie split");
    }
    // Check exact int16 eligibility boundaries and their immediate fallbacks.
    for(int n:{16,33,650}) for(int penalty:{-32768+n-1,-32768+n,32767-n,32767-n+1}) {
        Fixture f(n);f.input.noncanonical=penalty;f.input.gcag=penalty;f.input.atac=penalty;check(f.input);
    }
    // Valid legacy unsigned wrapping coordinates must fall back before any
    // invalid SIMD pointer is formed; the scalar deletion accesses indices 0..32.
    Fixture wrapping(33);wrapping.input.read_start=wrapping.input.donor_start=wrapping.input.acceptor_start=UINT64_MAX;
    wrapping.input.begin=1;wrapping.input.end=34;wrapping.input.intron=false;check(wrapping.input);
}
void motifs() {
    constexpr std::array<unsigned,7> alphabet{0,1,2,3,4,5,11};
    for(auto a:alphabet) for(auto b:alphabet) for(auto c:alphabet) for(auto d:alphabet) {
        Fixture f(33);
        // At the 16-lane boundary; cover all canonical and noncanonical tuples.
        f.genome[f.input.donor_start+16]=BaseCode(a);f.genome[f.input.donor_start+17]=BaseCode(b);
        f.genome[f.input.acceptor_start+14]=BaseCode(c);f.genome[f.input.acceptor_start+15]=BaseCode(d);
        f.input.noncanonical=-100;f.input.gcag=10;f.input.atac=20;check(f.input);
    }
    constexpr std::array<std::array<unsigned,4>,6> known{{{2,3,0,2},{1,3,0,1},{2,1,0,2},{1,3,2,1},{0,3,0,1},{2,3,0,3}}};
    for(int position:{0,15,16,31,32}) for(int code=1;code<=6;++code) {
        Fixture f(33);const auto& m=known[code-1];
        f.genome[f.input.donor_start+position+1]=BaseCode(m[0]);f.genome[f.input.donor_start+position+2]=BaseCode(m[1]);
        f.genome[f.input.acceptor_start+position-1]=BaseCode(m[2]);f.genome[f.input.acceptor_start+position]=BaseCode(m[3]);
        f.input.noncanonical=-100;f.input.gcag=10;f.input.atac=20;check(f.input);
        if(ss::scanAvx2(f.input).motif!=code) throw std::runtime_error("known motif missing");
    }
}
#if defined(__unix__)
struct Guarded {
    std::size_t page=static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
    void* mapping=mmap(nullptr,3*page,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
    BaseCode* data=nullptr;
    Guarded() {
        if(mapping==MAP_FAILED) throw std::runtime_error("mmap guard");
        data=reinterpret_cast<BaseCode*>(static_cast<char*>(mapping)+page);
        if(mprotect(data,page,PROT_READ|PROT_WRITE)!=0) throw std::runtime_error("mprotect guard");
        std::fill(data,data+page,BaseCode(0));
    }
    ~Guarded(){munmap(mapping,3*page);}
};
void guards() {
    for(int n:{1,15,16,17,31,32,33,150,151,650}) for(bool intron:{false,true}) for(bool donor_at_end:{false,true}) {
        Guarded read,genome;
        const auto d=donor_at_end ? genome.page-n-(intron?2:0) : (intron?1u:0u);
        const auto a=donor_at_end ? (intron?1u:0u) : genome.page-n;
        ss::Input input{{read.data+read.page-n,std::size_t(n)},{genome.data,genome.page},0,d,a,0,n,intron,-8,-4,-8};
        check(input);
        // Start at the first accessible read byte as well.
        input.read={read.data,std::size_t(n)};check(input);
    }
}
#endif
void bench() {
    std::mt19937 rng(20261205);
    for(const std::string kind:{"short","150","mixed","fallback"}) {
        std::vector<Fixture> fixtures;fixtures.reserve(256);
        for(int i=0;i<256;++i) {
            const int n=kind=="short" ? 1+i%15 : kind=="mixed" ? 1+i%151 : 150;
            fixtures.emplace_back(n,-1);
            auto& f=fixtures.back();
            for(auto& b:f.read) b=BaseCode(rng()%4);
            for(auto& b:f.genome) b=BaseCode(rng()%4);
            if(kind=="fallback") f.input.noncanonical=-1000000;
            check(f.input);
        }
        // The original loop may inline just as it did in sameMate. Module
        // calls remain external (IPO is off). This includes extraction overhead.
        const auto measure = [&](const char* name, auto kernel) {
            std::uint64_t checksum=0;
            const auto start=std::chrono::steady_clock::now();
            constexpr unsigned rounds=4000;
            for(unsigned repeat=0;repeat<rounds;++repeat) for(const auto& f:fixtures) {
                const auto out=kernel(f.input);
                checksum+=std::uint64_t(out.best)*97+std::uint64_t(out.split)*17+std::uint64_t(out.motif)*7+std::uint64_t(out.selected_penalty);
            }
            const auto ns=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count();
            std::cout<<kind<<' '<<name<<" ns/scan="<<ns/(rounds*fixtures.size())<<" checksum="<<checksum<<'\n';
        };
        measure("original-loop", [](const ss::Input& in){return originalLoop(in);});
        measure("module-scalar", [](const ss::Input& in){return ss::scanScalar(in);});
        measure("avx2", [](const ss::Input& in){return ss::scanAvx2(in);});
        measure("configured", [](const ss::Input& in){return ss::scanConfigured(in);});
    }
}
}
int main(int argc,char** argv) {
    try {
        selection();
        if(argc==2 && (std::string_view(argv[1])=="--selection" || std::string_view(argv[1])=="--selection-avx2")) {
            auto status=ss::initialize();
            if(std::string_view(argv[1])=="--selection-avx2" && !ss::avx2Supported()) {
                if(!std::holds_alternative<Failure>(status) || std::get<Failure>(status).kind!=ErrorKind::Config)
                    throw std::runtime_error("unsupported forced AVX2 accepted");
                std::cout<<"forced AVX2 correctly rejected on unsupported CPU\n";return 0;
            }
            if(const auto* error=std::get_if<Failure>(&status)) {std::cerr<<error->message<<'\n';return 1;}
            Fixture f(33);if(ss::scanConfigured(f.input)!=oracle(f.input)) throw std::runtime_error("configured scan");
        } else if(argc==2 && std::string_view(argv[1])=="--bench") bench();
        else {
            randomAndEdges();motifs();
#if defined(__unix__)
            guards();
#endif
            std::cout<<cases<<" independent scan comparisons passed; avx2="<<ss::avx2Supported()<<'\n';
        }
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
