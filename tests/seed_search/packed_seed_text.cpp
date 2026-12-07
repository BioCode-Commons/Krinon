#include "../../seed_search/packed_seed_text.hpp"
#include <chrono>
#include <cerrno>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif
#if defined(KRINON_TEST_WRAP_MADVISE)
namespace { bool advice_scope=false; int advice_error=0; unsigned advice_calls=0; bool advice_aligned=true; }
extern "C" int __real_madvise(void*,std::size_t,int);
extern "C" int __wrap_madvise(void* address,std::size_t length,int advice) {
    if (!advice_scope || advice!=MADV_HUGEPAGE) return __real_madvise(address,length,advice);
    ++advice_calls;
    const auto page=static_cast<std::uintptr_t>(::sysconf(_SC_PAGESIZE));
    advice_aligned=advice_aligned && page && reinterpret_cast<std::uintptr_t>(address)%page==0 &&
        length && length%page==0 && length<=15040 && length>=15040-2*page;
    if (advice_error) { errno=advice_error;return -1; }
    return 0;
}
#endif
using namespace krinon::star2711b;
using namespace krinon::star2711b::detail;
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
// Independent bit-by-bit packer, including arbitrary starting bit phases.
std::vector<std::uint64_t> oraclePack(std::span<const BaseCode> bases, unsigned phase, bool query) {
    std::vector<std::uint64_t> result((phase + 3*bases.size()+63)/64 + 1);
    for (std::size_t i=0;i<bases.size();++i) {
        auto code=static_cast<unsigned>(bases[i]);
        if (query && code>5) code=6;
        for (unsigned bit=0;bit<3;++bit)
            if (code & (1u<<bit)) {
                const auto position=phase+3*i+bit;
                result[position/64] |= std::uint64_t{1} << (position%64);
            }
    }
    return result;
}
std::vector<PackedPacker> packers() {
    std::vector<PackedPacker> result{PackedPacker::Scalar,
        std::get<PackedPacker>(selectPackedPacker("auto",packedPackerHasBmi2()))};
    if (packedPackerHasBmi2()) result.push_back(PackedPacker::Bmi2);
    return result;
}
void selection() {
    for (const bool supported : {false,true}) {
        for (const auto requested : {"scalar","auto","bmi2","","bad"}) {
            const auto result=selectPackedPacker(requested,supported);
            const bool fails=std::string_view(requested).empty() || std::string_view(requested)=="bad" ||
                (std::string_view(requested)=="bmi2" && !supported);
            if (fails) {
                const auto* failure=std::get_if<Failure>(&result);
                require(failure && failure->kind==ErrorKind::Config && failure->stage==Stage::Seed,
                    "packer selection did not reject invalid/unsupported setting");
            } else require(std::get<PackedPacker>(result)==
                (std::string_view(requested)=="scalar" || !supported ? PackedPacker::Scalar:PackedPacker::Bmi2),
                "packer selection differs");
        }
    }
#if defined(KRINON_PACKED_PACKER_DISABLE_BMI2)
    require(!packedPackerHasBmi2(),"portable build reports BMI2");
#endif
}
std::uint64_t packerCases=0;
void checkWords(const std::vector<std::uint64_t>& actual,const std::vector<BaseCode>& raw,bool query) {
    require(actual==oraclePack(raw,0,query),"packer words/tail/guard differ from independent bit oracle");
    ++packerCases;
}
void writerAndSegments() {
    std::mt19937 random(1234);
    for (unsigned prefix=0;prefix<64;++prefix) {
        // 3*prefix mod64 visits every writer bit phase. append24 must also
        // ignore high input bits, keep old pending bits and zero the guard.
        for (unsigned tail=0;tail<8;++tail) {
            std::vector<BaseCode> raw(prefix+8*19+tail);
            for (auto& base:raw) base=static_cast<BaseCode>(random()%8);
            std::vector<std::uint64_t> words((3*raw.size()+63)/64+1,~std::uint64_t{0});
            PackedSeedWriter writer(words.data());
            for (unsigned i=0;i<prefix;++i) writer.append(static_cast<unsigned>(raw[i]));
            for (unsigned block=0;block<19;++block) {
                std::uint32_t packed=0xff000000u;
                for (unsigned b=0;b<8;++b) packed|=static_cast<unsigned>(raw[prefix+8*block+b])<<(3*b);
                writer.append24(packed);
            }
            for (unsigned i=prefix+8*19;i<raw.size();++i) writer.append(static_cast<unsigned>(raw[i]));
            writer.finish();checkWords(words,raw,false);
        }
        for (unsigned size=0;size<80;++size) for (bool reverse:{false,true}) {
            std::vector<BaseCode> input(size),expected(prefix,BaseCode::GenomePadding);
            for (auto& base:input) base=static_cast<BaseCode>(random()%6);
            for (unsigned i=0;i<size;++i) {
                const auto b=static_cast<unsigned>(input[reverse ? size-1-i:i]);
                expected.push_back(static_cast<BaseCode>(reverse && b<4 ? 3-b:b));
            }
            expected.insert(expected.end(),5,BaseCode::N);
            for (const auto kernel:packers()) {
                std::vector<std::uint64_t> words((3*expected.size()+63)/64+1,~std::uint64_t{0});
                PackedSeedWriter writer(words.data());
                for (unsigned i=0;i<prefix;++i) writer.append(5);
                appendPackedSeedReference(writer,input,reverse,kernel);
                for (unsigned i=0;i<5;++i) writer.append(4);
                writer.finish();checkWords(words,expected,false);
            }
        }
    }
}
void queryPackers() {
    for (unsigned code=0;code<256;++code) for (unsigned tail=0;tail<8;++tail)
        for (unsigned alignment=0;alignment<8;++alignment) {
            std::vector<BaseCode> input(16+tail+alignment,static_cast<BaseCode>(code));
            const auto query=std::span<const BaseCode>(input).subspan(alignment);
            const auto expected=oraclePack(query,0,true);
            for (const auto kernel:packers()) {
                std::array<std::uint64_t,packedSeedQueryWords> words;
                words.fill(~std::uint64_t{0});
                const auto view=packSeedQueryWithPacker(query,words,kernel);
                require(view.size==query.size() && std::equal(expected.begin(),expected.end(),words.begin()),
                    "query clamp/unaligned load differs");
                ++packerCases;
            }
        }
    std::mt19937 random(744);
    for (const auto size:{0u,1u,7u,8u,9u,63u,64u,151u,649u,650u}) {
        std::vector<BaseCode> input(size);
        for (auto& b:input) b=static_cast<BaseCode>(random()%256);
        for (const auto kernel:packers()) {
            std::array<std::uint64_t,packedSeedQueryWords> words;
            words.fill(~std::uint64_t{0});
            packSeedQueryWithPacker(input,words,kernel);
            const auto expected=oraclePack(input,0,true);
            require(std::equal(expected.begin(),expected.end(),words.begin()),"query limit/tail/guard differs");
            ++packerCases;
        }
    }
}
void packerGuardPages() {
#if defined(__linux__)
    const auto page=static_cast<std::size_t>(::sysconf(_SC_PAGESIZE));
    auto* memory=static_cast<std::uint8_t*>(::mmap(nullptr,3*page,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0));
    require(memory!=MAP_FAILED && ::mprotect(memory+page,page,PROT_READ|PROT_WRITE)==0,"packer guard mapping failed");
    for (unsigned size=0;size<72;++size) for (bool at_end:{false,true}) {
        auto* pointer=reinterpret_cast<BaseCode*>(at_end ? memory+2*page-size:memory+page);
        for (unsigned i=0;i<size;++i) pointer[i]=static_cast<BaseCode>((i*57)%256);
        const std::span<const BaseCode> query(pointer,size);
        const auto expected=oraclePack(query,0,true);
        for (const auto kernel:packers()) {
            std::array<std::uint64_t,packedSeedQueryWords> words;
            packSeedQueryWithPacker(query,words,kernel);
            require(std::equal(expected.begin(),expected.end(),words.begin()),"guarded query differs");
            ++packerCases;
        }
        for (unsigned i=0;i<size;++i) pointer[i]=static_cast<BaseCode>(i%6);
        for (bool reverse:{false,true}) for (const auto kernel:packers()) {
            std::vector<BaseCode> raw;
            for (unsigned i=0;i<size;++i) {
                const auto code=static_cast<unsigned>(pointer[reverse ? size-1-i:i]);
                raw.push_back(static_cast<BaseCode>(reverse && code<4 ? 3-code:code));
            }
            std::vector<std::uint64_t> words((3*size+63)/64+1,~std::uint64_t{0});
            PackedSeedWriter writer(words.data());
            appendPackedSeedReference(writer,query,reverse,kernel);
            writer.finish();checkWords(words,raw,false);
        }
    }
    ::munmap(memory,3*page);
#endif
}
std::uint64_t checkedCases=0;
void compare(std::span<const BaseCode> raw, PackedSeedView query,
    std::span<const BaseCode> bytes, PackedSeedView genome, std::uint64_t position,
    std::uint64_t known) {
    const auto available=position<=bytes.size() ? bytes.size()-position : 0;
    const auto limit=std::min<std::uint64_t>(raw.size(),available);
    auto expected=std::min(known,limit);
    while (expected<limit && raw[expected]==bytes[position+expected]) ++expected;
    const auto actual=packedSeedPrefix(raw,query,genome,position,known);
    require(actual==expected,"packed match length differs from scalar oracle");
    if (actual<limit) {
        const auto a=static_cast<unsigned>(raw[actual]);
        const auto b=genome.at(position+actual);
        const auto original=static_cast<unsigned>(bytes[position+expected]);
        require(a!=b && (a>b)==(a>original) && (a<b)==(a<original),
            "first difference ordering differs from raw scalar oracle");
    }
    ++checkedCases;
}
void physical() {
    const auto maximum=std::numeric_limits<std::uint64_t>::max();
    for (const auto n : {maximum,maximum/2,maximum/3}) {
        require(!packedSeedLayout(n,0,0),"forward overflow accepted");
        require(!packedSeedLayout(0,n,0),"synthetic overflow accepted");
    }
    const auto production=packedSeedLayout(3348661150ULL,0,6697322380ULL);
    require(production && production.bytes==2511495904ULL,"production packed allocation differs");

    std::mt19937 random(121);
    for (const auto n : {0u,1u,20u,21u,22u,42u,63u,64u,65u,130u}) {
        std::vector<BaseCode> forward(n),synthetic(n/2),physical;
        for (auto& base:forward) base=static_cast<BaseCode>(random()%6);
        for (auto& base:synthetic) base=static_cast<BaseCode>(random()%6);
        for (const auto& part : {forward,synthetic}) {
            physical.insert(physical.end(),part.begin(),part.end());
            physical.insert(physical.end(),20,BaseCode::GenomePadding);
            for (auto it=part.rbegin();it!=part.rend();++it) {
                const auto code=static_cast<unsigned>(*it);
                physical.push_back(static_cast<BaseCode>(code<4 ? 3-code : code));
            }
            physical.insert(physical.end(),20,BaseCode::GenomePadding);
        }
        const auto layout=inspectPackedSeedText(forward,synthetic,physical.size());
        require(bool(layout),"valid physical layout rejected");
        for (const auto kernel:packers()) {
        PackedSeedText packed(forward,synthetic,layout,kernel);
        const auto expected=oraclePack(physical,0,false);
        require(std::equal(expected.begin(),expected.end(),packed.storage().begin(),packed.storage().end()),
            "physical forward/pad/RC/synthetic/guard differs");
        for (std::size_t i=0;i<physical.size();++i)
            require(packed.view().at(i)==static_cast<unsigned>(physical[i]),"physical decode differs");
        }
        require(!inspectPackedSeedText(forward,synthetic,physical.size()+1),"physical mismatch accepted");
    }
    for (unsigned code=6;code<=255;++code) {
        const std::array invalid{static_cast<BaseCode>(code)};
        const std::array valid{BaseCode::A};
        require(!inspectPackedSeedText(invalid,valid,84),"invalid forward code accepted");
        require(!inspectPackedSeedText(valid,invalid,84),"invalid synthetic code accepted");
    }
    require(!inspectPackedSeedText({}, {}, std::numeric_limits<std::uint64_t>::max()),"invalid size accepted");
}
void phases() {
    std::mt19937 random(8372);
    for (unsigned gp=0;gp<64;++gp) for (unsigned qp=0;qp<64;++qp) {
        for (const auto length : {0u,1u,2u,20u,21u,22u,41u,42u,43u,62u,63u,64u,65u}) {
            std::vector<BaseCode> genome(length+7);
            for (auto& c:genome) c=static_cast<BaseCode>(random()%6);
            const auto packed=oraclePack(genome,gp,false);
            const PackedSeedView view{packed.data(),gp,genome.size()};
            const auto start=3u;
            std::vector<BaseCode> query(genome.begin()+start,genome.begin()+start+length);
            for (unsigned difference=0;difference<=length;++difference) {
                const auto saved=difference<length ? query[difference] : BaseCode::A;
                if (difference<length) query[difference]=static_cast<BaseCode>((static_cast<unsigned>(saved)+1)%6);
                const auto qpacked=oraclePack(query,qp,true);
                const PackedSeedView qview{qpacked.data(),qp,query.size()};
                for (const auto known : {0u, std::min(1u,difference), difference}) {
                    compare(query,qview,genome,view,start,known);
                    compare(query,{},genome,view,start,known);
                }
                if (difference<length) query[difference]=saved;
            }
        }
    }
}
void boundsAndCodes() {
    for (unsigned code=0;code<256;++code) for (unsigned ref=0;ref<=5;++ref) {
        std::vector<BaseCode> genome(65,static_cast<BaseCode>(ref));
        const auto packed=oraclePack(genome,0,false);
        for (const auto diff : {0u,1u,20u,21u,41u,42u,63u,64u}) {
            auto query=genome;query[diff]=static_cast<BaseCode>(code);
            std::array<std::uint64_t,packedSeedQueryWords> words;
            const auto q=packSeedQuery(query,words);
            compare(query,q,genome,{packed.data(),0,genome.size()},0,0);
        }
    }
    for (unsigned size=0;size<=85;++size) {
        const std::vector<BaseCode> genome(size,BaseCode::A);
        const auto packed=oraclePack(genome,0,false);
        const std::vector<BaseCode> query(128,BaseCode::A);
        std::array<std::uint64_t,packedSeedQueryWords> words;
        const auto q=packSeedQuery(query,words);
        for (unsigned position=0;position<=size+1;++position) {
            for (const auto known : {0u,1u,20u,21u,42u,63u,128u}) {
                compare(query,q,genome,{packed.data(),0,size},position,known);
                compare(query,{},genome,{packed.data(),0,size},position,known);
            }
        }
    }
#if defined(__linux__)
    const auto page=static_cast<std::size_t>(::sysconf(_SC_PAGESIZE));
    auto* mapping=static_cast<std::uint8_t*>(::mmap(nullptr,3*page,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0));
    require(mapping!=MAP_FAILED,"guard mmap failed");
    require(::mprotect(mapping+page,page,PROT_READ|PROT_WRITE)==0,"guard mprotect failed");
    for (unsigned phase=0;phase<64;++phase) for (unsigned size=0;size<=85;++size) {
        const std::vector<BaseCode> genome(size,BaseCode::A),raw(size+23,BaseCode::A);
        const auto packed=oraclePack(genome,phase,false);
        auto* end=reinterpret_cast<std::uint64_t*>(mapping+2*page);
        auto* guarded=end-packed.size();
        std::copy(packed.begin(),packed.end(),guarded);
        std::array<std::uint64_t,packedSeedQueryWords> words;
        compare(raw,packSeedQuery(raw,words),genome,{guarded,phase,size},0,0);
    }
    ::munmap(mapping,3*page);
#endif
}
void advice() {
#if defined(KRINON_TEST_WRAP_MADVISE)
    const std::vector<BaseCode> forward(20000,BaseCode::N);
    const auto layout=inspectPackedSeedText(forward,{},40080);
    for (const auto* setting : {static_cast<const char*>(nullptr),"0","true","1"}) {
        for (const auto error : {0,ENOMEM,EINVAL}) {
            if (setting) ::setenv("KRINON_INDEX_ANON_HUGE",setting,1);else ::unsetenv("KRINON_INDEX_ANON_HUGE");
            advice_calls=0;advice_error=error;advice_aligned=true;advice_scope=true;
            PackedSeedText text(forward,{},layout);
            advice_scope=false;
            const bool enabled=setting && std::string_view(setting)=="1";
            require(advice_calls==(enabled ? 1u:0u) && advice_aligned,"packed advice call/range differs");
            for (unsigned i=0;i<40080;++i) {
                const auto expected=(i<20000 || (i>=20020 && i<40020)) ? 4u:5u;
                require(text.view().at(i)==expected,"packed advice failure changed text");
            }
        }
    }
    ::unsetenv("KRINON_INDEX_ANON_HUGE");
#endif
}
// Compiler barrier makes repeated equal inputs observable without changing
// their requested match length. It contributes the same overhead to both modes.
inline void benchmarkBarrier(const void* pointer) {
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" : : "r"(pointer) : "memory");
#else
    (void)pointer;
#endif
}
void microbenchmark() {
    std::vector<PackedPacker> modes{PackedPacker::Scalar};
    if (packedPackerHasBmi2()) modes.push_back(PackedPacker::Bmi2);
    for (const auto length:{151u,650u}) {
        std::vector<BaseCode> original(length);
        for (unsigned i=0;i<length;++i) original[i]=static_cast<BaseCode>((i*57)%256);
        std::uint64_t wanted=0;
        for (const auto mode:modes) {
            auto query=original;
            std::array<std::uint64_t,packedSeedQueryWords> words;
            std::uint64_t checksum=0;
            constexpr unsigned repeats=200000;
            const auto start=std::chrono::steady_clock::now();
            for (unsigned i=0;i<repeats;++i) {
                query[i%length]=static_cast<BaseCode>(i%256);
                benchmarkBarrier(query.data());
                const auto view=packSeedQueryWithPacker(query,words,mode);
                checksum+=view.block(i%length);
            }
            const auto ns=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-start).count()/repeats;
            if (mode==PackedPacker::Scalar) wanted=checksum;else require(checksum==wanted,"query benchmark checksum differs");
            std::cout<<"query_pack mode="<<packedPackerName(mode)<<" length="<<length<<" ns="<<ns<<" checksum="<<checksum<<'\n';
        }
        for (const auto mismatch:{0u,8u,length/2,length-1,length}) for (const auto views:{1u,4u,16u}) {
            const std::vector<BaseCode> genome(length,BaseCode::A);
            auto raw=genome;
            if (mismatch<length) raw[mismatch]=BaseCode::C;
            const auto reference_words=oraclePack(genome,0,false);
            const PackedSeedView reference{reference_words.data(),0,length};
            wanted=0;
            for (const auto mode:modes) {
                std::uint64_t checksum=0;
                std::array<std::uint64_t,packedSeedQueryWords> words;
                constexpr unsigned repeats=40000;
                const auto started=std::chrono::steady_clock::now();
                for (unsigned i=0;i<repeats;++i) {
                    benchmarkBarrier(raw.data());
                    const auto packed=packSeedQueryWithPacker(raw,words,mode);
                    for (unsigned view=0;view<views;++view) {
                        const auto offset=view ? (view*7+i)%32 : 0;
                        checksum+=packedSeedPrefix(std::span<const BaseCode>(raw).subspan(offset),
                            packed.subspan(offset,length-offset),reference,offset,0);
                    }
                }
                const auto ns=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-started).count()/repeats;
                if (mode==PackedPacker::Scalar) wanted=checksum;else require(checksum==wanted,"pack+subview benchmark checksum differs");
                std::cout<<"pack_plus_compare mode="<<packedPackerName(mode)<<" length="<<length<<" mismatch="<<mismatch
                         <<" subviews="<<views<<" ns="<<ns<<" checksum="<<checksum<<'\n';
            }
        }
    }
    std::vector<BaseCode> forward(8*1024*1024+3),synthetic(1024*1024+5);
    for (unsigned i=0;i<forward.size();++i) forward[i]=static_cast<BaseCode>(i%6);
    for (unsigned i=0;i<synthetic.size();++i) synthetic[i]=static_cast<BaseCode>((i*7+3)%6);
    const auto layout=inspectPackedSeedText(forward,synthetic,2*(forward.size()+synthetic.size())+80);
    require(bool(layout),"constructor benchmark layout invalid");
    std::uint64_t wanted=0;
    for (const auto mode:modes) for (unsigned trial=0;trial<3;++trial) {
        const auto started=std::chrono::steady_clock::now();
        PackedSeedText text(forward,synthetic,layout,mode);
        const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        std::uint64_t checksum=0;
        for (const auto word:text.storage()) checksum=(checksum<<7 | checksum>>57)^word;
        if (mode==PackedPacker::Scalar && trial==0) wanted=checksum;else require(checksum==wanted,"constructor checksum differs");
        std::cout<<"constructor mode="<<packedPackerName(mode)<<" trial="<<trial<<" physical="<<layout.length
                 <<" bytes="<<layout.bytes<<" seconds="<<seconds<<" checksum="<<checksum<<'\n';
    }
}

}
int main(int argc,char**) {
    try {
        if (argc>1) { microbenchmark(); return 0; }
        selection(); writerAndSegments(); queryPackers(); packerGuardPages();
        physical(); phases(); boundsAndCodes(); advice();
        std::cout<<checkedCases<<" packed prefix scalar-oracle cases passed; "<<packerCases<<" packer oracle cases; BMI2="<<packedPackerHasBmi2()<<"\n";
        return 0;
    } catch (const std::exception& error) { std::cerr<<error.what()<<'\n';return 1; }
}
