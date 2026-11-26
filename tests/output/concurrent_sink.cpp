#include "../../output/sink.hpp"
#include <atomic>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <set>
using namespace krinon::star2711b;
void check(Status status) {
    if(auto* e=std::get_if<Failure>(&status))throw std::runtime_error(e->message);
}
int main(int argc,char** argv) {
    if(argc!=2)return 2;
    const std::filesystem::path dir(argv[1]);std::filesystem::create_directories(dir);
    try {
        OutputFiles files{dir/"output.sam",{}, {}, {}};
        auto opened=bufferedSamSinkBackend().open(files);
        if(auto* e=std::get_if<Failure>(&opened))throw std::runtime_error(e->message);
        auto sink=std::get<std::unique_ptr<IOutputSink>>(std::move(opened));
        const std::string header="@HD\tVN:1.4\n";
        check(sink->begin(std::as_bytes(std::span(header))));
        std::atomic<bool> failed{false};std::vector<std::jthread> workers;
        for(unsigned w=0;w<32;++w)workers.emplace_back([&,w] {
            for(unsigned b=0;b<100;++b) {
                const auto id=w*100+b;
                const auto text=std::to_string(id)+"/1\n"+std::to_string(id)+"/2\n";
                auto bytes=std::as_bytes(std::span(text));
                OutputBatch batch{{id}, {EncodedFragment{{0,id},{bytes.begin(),bytes.end()},{}}}};
                if(std::holds_alternative<Failure>(sink->submit(std::move(batch))))failed=true;
            }
        });
        workers.clear();if(failed)throw std::runtime_error("concurrent write failed");
        check(sink->finish({},{}));
        std::ifstream input(files.sam);std::string line,second;std::getline(input,line);
        if(line+"\n"!=header)throw std::runtime_error("header overwritten");
        std::set<unsigned> seen;
        while(std::getline(input,line)) {
            const auto id=std::stoul(line);
            if(!std::getline(input,second) || second!=std::to_string(id)+"/2" ||
                line!=std::to_string(id)+"/1" || !seen.insert(id).second)
                throw std::runtime_error("fragment bytes interleaved or duplicated");
        }
        if(seen.size()!=3200)throw std::runtime_error("output records lost");
        files.sam="/dev/full";
        auto bad=bufferedSamSinkBackend().open(files);
        if(auto* ptr=std::get_if<std::unique_ptr<IOutputSink>>(&bad)) {
            if(!std::holds_alternative<Failure>((*ptr)->begin(std::as_bytes(std::span(header)))))
                throw std::runtime_error("output error ignored");
            (*ptr)->cancel();
        } else throw std::runtime_error("cannot open /dev/full");
        std::filesystem::remove_all(dir);
    } catch(const std::exception& e) {std::filesystem::remove_all(dir);std::cerr<<e.what()<<'\n';return 1;}
}
