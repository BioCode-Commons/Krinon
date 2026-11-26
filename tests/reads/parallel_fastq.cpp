#include "../../reads/raw.hpp"
#include <atomic>
#include <fstream>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <thread>
using namespace krinon::star2711b;
namespace {
void check(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
template<class T> T take(Result<T> value) {
    if (auto* e=std::get_if<Failure>(&value)) throw std::runtime_error(e->message);
    return std::get<T>(std::move(value));
}
void records(const std::filesystem::path& path, unsigned count, unsigned mate, unsigned length=512) {
    std::ofstream out(path);
    const std::string seq(length,'A'+mate), qual(length,'I');
    for (unsigned i=0;i<count;++i) {
        const auto eol=i%2 ? "\n" : "\r\n";
        out<<"@r"<<i<<'/'<<mate<<eol<<seq<<eol<<'+'<<eol<<qual;
        if(i+1<count) out<<eol;
    }
    check(bool(out),"fixture write failed");
}
void consume(InputSpec spec,unsigned threads,unsigned expected,unsigned per_group,unsigned length=512) {
    auto source=take(fastqSourceBackend().open(spec));
    check(std::holds_alternative<std::monostate>(source->prepareParallel(1ULL<<20,threads)),"prepare failed");
    check(source->concurrentReads(),"source not concurrent");
    std::vector<std::atomic<unsigned>> seen(expected);
    std::atomic<unsigned> count{0};std::string error;std::mutex mutex;
    std::vector<std::jthread> workers;
    for(unsigned w=0;w<threads;++w) workers.emplace_back([&] {
        try {
            while(auto batch=take(source->next(1ULL<<20))) for(auto& raw:batch->fragments) {
                check(raw.id.ordinal<expected,"ordinal outside limit");
                check(raw.id.file_group==raw.id.ordinal/per_group,"group mismatch");
                check(seen[raw.id.ordinal].fetch_add(1)==0,"duplicate ordinal");
                for(unsigned mate=0;mate<(spec.layout==Layout::PE?2U:1U);++mate) {
                    const auto& r=*raw.mates[mate];
                    check(r.header=="@r"+std::to_string(raw.id.ordinal%per_group)+"/"+std::to_string(mate),"mate header changed");
                    check(r.sequence==std::string(length,'A'+mate) && r.quality==std::string(length,'I'),"record bytes changed");
                }
                ++count;
            }
        } catch(const std::exception& e) { source->cancel();std::lock_guard lock(mutex);error=e.what(); }
    });
    workers.clear();check(error.empty(),error.c_str());check(count==expected,"lost records");
}
void invalid(const std::filesystem::path& file,const std::string& data) {
    {std::ofstream out(file);out<<data;}
    auto source=take(fastqSourceBackend().open(InputSpec{Layout::SE,{{{file,{}}}},{},{}}));
    check(std::holds_alternative<Failure>(source->next(1<<20)),"invalid input accepted");
}
}
int main(int argc,char** argv) {
    if(argc!=2)return 2;
    const std::filesystem::path dir(argv[1]);std::filesystem::create_directories(dir);
    try {
        auto a=dir/"a.fq", b=dir/"b.fq";
        // More than one full bounded input window per mate, forcing safe recycling.
        constexpr unsigned n=140000;
        records(a,n,0);records(b,n,1);
        for(unsigned threads:{1U,32U}) {
            consume({Layout::SE,{{{a,{}}}},{},{}},threads,n,n);
            consume({Layout::PE,{{{a,b}}},{},{}},threads,n,n);
            consume({Layout::PE,{{{a,b}}},{},10003},threads,10003,n);
        }
        records(a,7,0);records(b,7,1);
        consume({Layout::PE,{{{a,b}},{{a,b}}},{},{}},32,14,7);
        // A record's individual sequence and quality lines span several blocks.
        records(a,1,0,(4<<20)+3);
        consume({Layout::SE,{{{a,{}}}},{},{}},32,1,1,(4<<20)+3);
        for(auto text:{"bad\nA\n+\nI\n","@r\nA\nx\nI\n","@r\nAA\n+\nI\n","@r\nA\n+\n"}) invalid(a,text);
        records(a,3,0);records(b,2,1);
        auto mismatch=take(fastqSourceBackend().open({Layout::PE,{{{a,b}}},{},{}}));
        check(std::holds_alternative<Failure>(mismatch->next(1<<20)),"mate count mismatch accepted");
        auto cancelled=take(fastqSourceBackend().open({Layout::SE,{{{a,{}}}},{},{}}));
        cancelled->cancel();check(std::holds_alternative<Failure>(cancelled->next(1<<20)),"cancel ignored");
        check(std::holds_alternative<Failure>(fastqSourceBackend().open({Layout::SE,{},{},{}})),"empty groups accepted");
        std::filesystem::remove_all(dir);
    } catch(const std::exception& e) {std::filesystem::remove_all(dir);std::cerr<<e.what()<<'\n';return 1;}
}
