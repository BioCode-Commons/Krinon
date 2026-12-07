#include "../index/krinon_tail_extension.hpp"
#include <charconv>
#include <chrono>
#include <iostream>
using namespace krinon::star2711b;
int main(int argc,char** argv) {
    std::filesystem::path directory;unsigned threads=1;
    for(int i=1;i<argc;++i) {
        const std::string_view flag=argv[i];
        if(flag=="--help") {std::cout<<"krinon-build-tail-extension --genomeDir DIR [--runThreadN 1]\n";return 0;}
        if(++i==argc) {std::cerr<<"missing argument\n";return 2;}
        const std::string_view value=argv[i];
        if(flag=="--genomeDir")directory=value;
        else if(flag=="--runThreadN") {
            const auto r=std::from_chars(value.data(),value.data()+value.size(),threads);
            if(r.ec!=std::errc{} || r.ptr!=value.data()+value.size() || !threads || threads>256)return 2;
        }else return 2;
    }
    if(directory.empty())return 2;
    const auto started=std::chrono::steady_clock::now();
    const auto artifact=directory/krinon_tail_extension_file;
    if(std::filesystem::exists(artifact)) {std::cerr<<"tail8 destination exists; refusing overwrite\n";return 1;}
    auto loaded=loadGenomeReference(directory);
    if(auto* e=std::get_if<Failure>(&loaded)){std::cerr<<e->message<<'\n';return 1;}
    auto reference=std::get<std::shared_ptr<const GenomeReferenceData>>(std::move(loaded));
    SuffixArrayIndexBackend core({},false);
    auto index=core.load({"krinon-sa",directory/"index.sa",{}},reference);
    if(auto* e=std::get_if<Failure>(&index)){std::cerr<<e->message<<'\n';return 1;}
    KrinonTailExtensionBackend backend;
    const auto result=backend.convert(directory/krinon_search_extension_file,artifact,std::get<SearchIndexLease>(index),reference,threads);
    if(auto* e=std::get_if<Failure>(&result)){std::cerr<<e->message<<'\n';return 1;}
    std::cout<<artifact<<"\nbytes="<<std::filesystem::file_size(artifact)<<"\nseconds="
             <<std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<<'\n';
}
