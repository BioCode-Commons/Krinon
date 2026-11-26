// Linker syscall wrappers exercise real reader/writer retries and hard failures.
#include "../../reads/raw.hpp"
#include "../../output/sink.hpp"
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unistd.h>
using namespace krinon::star2711b;
namespace {
enum class Fault { None, ShortAndInterrupted, Error, Zero };
std::atomic<Fault> read_fault{Fault::None}, write_fault{Fault::None};
std::atomic<unsigned> read_calls{0}, write_calls{0};
void require(bool ok,const char* message) { if(!ok)throw std::runtime_error(message); }
template<class T> T take(Result<T> result) {
    if(auto* error=std::get_if<Failure>(&result))throw std::runtime_error(error->message);
    return std::get<T>(std::move(result));
}
std::string bytes(const std::filesystem::path& path) {
    std::ifstream input(path,std::ios::binary);
    return {std::istreambuf_iterator<char>(input),std::istreambuf_iterator<char>()};
}
}
extern "C" ssize_t __real_pread(int,void*,size_t,off_t);
extern "C" ssize_t __real_pwrite(int,const void*,size_t,off_t);
extern "C" ssize_t __wrap_pread(int fd,void* data,size_t size,off_t offset) {
    const auto call=read_calls.fetch_add(1);const auto fault=read_fault.load();
    if(fault==Fault::Error) { errno=EIO;return -1; }
    if(fault==Fault::Zero)return 0;
    if(fault==Fault::ShortAndInterrupted) {
        if(call==0) { errno=EINTR;return -1; }
        size=std::min(size,size_t{7});
    }
    return __real_pread(fd,data,size,offset);
}
extern "C" ssize_t __wrap_pwrite(int fd,const void* data,size_t size,off_t offset) {
    const auto call=write_calls.fetch_add(1);const auto fault=write_fault.load();
    if(fault==Fault::Error) { errno=ENOSPC;return -1; }
    if(fault==Fault::Zero)return 0;
    if(fault==Fault::ShortAndInterrupted) {
        if(call==0) { errno=EINTR;return -1; }
        size=std::min(size,size_t{3});
    }
    return __real_pwrite(fd,data,size,offset);
}
int main(int argc,char** argv) {
    if(argc!=2)return 2;
    const std::filesystem::path dir(argv[1]);std::filesystem::create_directories(dir);
    try {
        const auto fastq=dir/"input.fq";
        {std::ofstream out(fastq);out<<"@read\nACGTA\n+\nIIIII\n";}
        for(auto fault:{Fault::ShortAndInterrupted,Fault::Error,Fault::Zero}) {
            read_fault=fault;read_calls=0;
            auto source=take(fastqSourceBackend().open({Layout::SE,{{{fastq,{}}}},{},{}}));
            auto result=source->next(1<<20);
            if(fault==Fault::ShortAndInterrupted) {
                auto batch=take(std::move(result));
                require(batch && batch->fragments.size()==1,"short read lost record");
                const auto& read=*batch->fragments[0].mates[0];
                require(read.header=="@read" && read.sequence=="ACGTA" && read.quality=="IIIII","short read changed bytes");
                require(read_calls>2,"read retry was not exercised");
                require(!take(source->next(1<<20)),"EOF missing after short reads");
            } else require(std::holds_alternative<Failure>(result),"hard read error ignored");
        }
        read_fault=Fault::None;
        const std::string content="@HD\tVN:1.4\n@SQ\tSN:chr1\tLN:100\n";
        for(auto fault:{Fault::ShortAndInterrupted,Fault::Error,Fault::Zero}) {
            write_fault=fault;write_calls=0;
            auto sink=take(bufferedSamSinkBackend().open({dir/"output.sam",{},{},{}}));
            auto result=sink->begin(std::as_bytes(std::span(content)));
            if(fault==Fault::ShortAndInterrupted) {
                require(std::holds_alternative<std::monostate>(result),"short write did not recover");
                require(write_calls>2,"write retry was not exercised");
                require(std::holds_alternative<std::monostate>(sink->finish({},{})),"finish failed");
                require(bytes(dir/"output.sam")==content,"short write changed bytes");
            } else {
                require(std::holds_alternative<Failure>(result),"hard write error ignored");sink->cancel();
            }
        }
        std::filesystem::remove_all(dir);
    } catch(const std::exception& e) {std::filesystem::remove_all(dir);std::cerr<<e.what()<<'\n';return 1;}
}
