#include "../../reads/raw.hpp"

#include <atomic>
#include <fstream>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <zlib.h>

using namespace krinon::star2711b;
using Path=std::filesystem::path;
namespace {
void check(bool ok,const char* msg) { if (!ok) throw std::runtime_error(msg); }
template<class T> T take(Result<T> r) {
    if (auto* e=std::get_if<Failure>(&r)) throw std::runtime_error(e->message);
    return std::get<T>(std::move(r));
}
void member(const Path& p,std::string_view text,bool append=false) {
    auto file=gzopen(p.c_str(),append?"ab1":"wb1");
    check(file,"open fixture");
    if (!text.empty()) check(gzwrite(file,text.data(),text.size())==int(text.size()),"write fixture");
    check(gzclose(file)==Z_OK,"close fixture");
}
void reject(InputSpec spec) {
    auto src=take(openReadSource(spec));
    take(src->prepareParallel(1<<20,32));
    for (;;) {
        auto value=src->next(1<<20);
        if (std::holds_alternative<Failure>(value)) break;
        check(bool(std::get<std::optional<ReadBatch>>(value)),"invalid input accepted");
    }
}
void consume(InputSpec spec,bool fasta,unsigned group_size,unsigned expected) {
    auto src=take(openReadSource(spec));
    take(src->prepareParallel(1<<20,32));
    check(src->concurrentReads(),"expected concurrent source");
    std::vector<std::atomic<unsigned>> seen(expected);
    std::atomic<unsigned> total=0;
    std::mutex mutex;
    std::string message;
    std::vector<std::jthread> workers;
    for (int t=0;t<32;++t) workers.emplace_back([&]{
        try {
            while (auto b=take(src->next(1<<20))) {
                for (auto& f:b->fragments) {
                    const auto n=f.id.ordinal;
                    check(n<expected && n/group_size==f.id.file_group,"fragment numbering");
                    check(!seen[n].fetch_add(1),"duplicate ordinal");
                    check(f.format==(fasta?FastxFormat::Fasta:FastxFormat::Fastq),"record type");
                    for (unsigned j=0;j<2;++j) {
                        const auto& r=f.mates[j].value();
                        check(r.header==(fasta?">":"@")+std::to_string(n%group_size)+"/"+std::to_string(j),"wrong mate");
                        check(r.sequence==std::string(137+j,'A'+j),"sequence");
                        check(r.quality==(fasta?"*":std::string(137+j,'@')),"quality");
                    }
                    ++total;
                }
            }
        } catch (const std::exception& e) {
            src->cancel();
            std::lock_guard lock(mutex);
            message=e.what();
        }
    });
    workers.clear();
    check(message.empty(),message.c_str());
    check(total==expected,"lost records");
}
void cases(const Path& dir) {
    const auto a=dir/"one",b=dir/"two",c=dir/"tag";
    constexpr unsigned n=50003;
    for (bool fasta:{false,true}) {
        for (unsigned j=0;j<2;++j) {
            std::string data;
            for (unsigned i=0;i<n;++i) {
                data+=(fasta?">":"@")+std::to_string(i)+"/"+std::to_string(j)+"\r\n";
                if (fasta) data+=std::string(31,'A'+j)+"\r\n"+std::string(106+j,'A'+j);
                else data+=std::string(137+j,'A'+j)+"\n+description\n"+std::string(137+j,'@');
                if (i+1!=n) data+=(i%2?"\n":"\r\n");
            }
            const auto& file=j?b:a;
            if (fasta && !j) {std::ofstream(file)<<data;continue;}
            const auto cut=data.size()/3;
            member(file,std::string_view(data).substr(0,cut));
            member(file,"",true);
            member(file,std::string_view(data).substr(cut),true);
        }
        InputSpec spec{Layout::PE,{{{a,b}},{{a,b}}},{"zcat"},n+1025};
        consume(spec,fasta,n,n+1025);
        spec.readMapNumber.reset();
        consume(spec,fasta,n,n*2);
        auto src=take(openReadSource(spec));
        take(src->prepareParallel(1<<20,32,2));
        check(take(src->next(1<<20))->fragments.size()==2 && !take(src->next(1<<20)),"prepare limit");
        auto busy=take(openReadSource(spec));
        check(bool(take(busy->next(1<<20))),"unexpected EOF");
        busy->cancel();
    }
    // Explicit cat must respect the global limit even when it consumes the
    // last record in one group and the rest of the next group is invalid.
    std::ofstream(a)<<"@1\nA\n+\nI\n";
    std::ofstream(b)<<"@2\nG\n+\nI\nbad\n";
    InputSpec cat{Layout::SE,{{{a,{}}},{{b,{}}}},{"cat"},2};
    auto plain=take(openReadSource(cat));
    check(plain->concurrentReads(),"plain cat did not support concurrent reads");
    check(take(plain->next(1<<20))->fragments.at(0).id.file_group==0,"first group");
    check(take(plain->next(1<<20))->fragments.at(0).id.file_group==1,"second group");
    check(!take(plain->next(1<<20)),"global cat limit");
    std::ofstream(c)<<"@bar\nC\n+\nJ\n";
    cat.groups.back().barcode=c;
    auto mixed=take(openReadSource(cat));
    check(take(mixed->next(1<<20))->barcodes.reads.empty(),"unexpected external barcode");
    check(take(mixed->next(1<<20))->barcodes.reads.at(0).sequence=="C","missing external barcode");
    cat.groups.back().barcode.clear();
    cat.readMapNumber.reset();
    reject(cat);
    // A single cat group can also contain mixed formats. Keep its streaming
    // path even if the initial record in both files looks like plain FASTQ.
    InputSpec paired_cat{Layout::PE,{{{a,b}}},{"cat"},{}};
    std::ofstream(a)<<"@x/1\nA\n+\nI\n";
    std::ofstream(b)<<"@x/2\nG\n+\nJ\n@y/2\nT\n+\n";
    for (unsigned limit:{1u,2u}) {
        paired_cat.readMapNumber=limit;
        auto limited=take(openReadSource(paired_cat));
        take(limited->prepareParallel(1<<20,32,limit==1 ? 2 : 1));
        auto pair=take(limited->next(1<<20));
        check(pair && pair->fragments.size()==1 && pair->fragments[0].mates[0]->sequence=="A" &&
              pair->fragments[0].mates[1]->sequence=="G" && !take(limited->next(1<<20)),
              "single cat group did not stop at the smaller limit");
    }
    paired_cat.readMapNumber.reset();
    reject(paired_cat);
    std::ofstream(b)<<"@x/2\nG\n+\nJ\n>y/2\nCT\n";
    reject(paired_cat);
    std::ofstream(a,std::ios::app)<<">y/1\nA\nC\n";
    {
        auto source=take(openReadSource(paired_cat));
        auto pair=take(source->next(1<<20));
        check(pair && pair->fragments.size()==2 && pair->fragments[0].format==FastxFormat::Fastq &&
              pair->fragments[1].format==FastxFormat::Fasta && pair->fragments[1].mates[0]->sequence=="AC" &&
              pair->fragments[1].mates[1]->sequence=="CT" && !take(source->next(1<<20)),
              "single cat group with FASTQ followed by FASTA");
    }
    std::filesystem::resize_file(a,0);
    std::ofstream(b)<<"@x/2\nG\n+\nJ\n";
    reject(paired_cat);
    // Report a truncated mate stream even when the longer input exceeds the prefetch window.
    std::filesystem::resize_file(b,(128u<<20)+1);
    paired_cat.readMapNumber=1;
    reject(paired_cat);
    // CR and LF straddle the first payload boundary. The next two FASTQ
    // records each need more than the reserved prefix in both mates.
    for (const auto& path : {a,b}) {
        const char base=path==a ? 'A' : 'T';
        std::ofstream file(path,std::ios::binary);
        file<<'@'<<std::string((1u<<20)-2,'h')<<"\r\nG\n+\nI\n";
        for (unsigned i=0;i<2;++i) {
            const auto len=(2u<<20)+i+5;
            file<<"@long"<<i<<'\n'<<std::string(len,base)<<"\n+\n"<<std::string(len,'@')<<'\n';
        }
        file<<"@last\nT\n+\nJ";
    }
    paired_cat.readMapNumber.reset();
    {
        auto source=take(openReadSource(paired_cat));
        auto x=take(source->next(1<<20));
        check(x && x->fragments.size()==4 && !take(source->next(1<<20)),"large FASTQ count");
        for (unsigned m=0;m<2;++m) {
            check(x->fragments[0].mates[m]->header=="@"+std::string((1u<<20)-2,'h'),"split CRLF");
            for (unsigned i=0;i<2;++i) {
                const auto& mate=*x->fragments[i+1].mates[m];
                const auto len=(2u<<20)+i+5;
                check(mate.sequence==std::string(len,m==0?'A':'T') && mate.quality==std::string(len,'@'),
                      "large FASTQ data");
            }
            check(x->fragments.back().mates[m]->header=="@last","lost tail");
        }
    }
    // Stored gzip data is large enough to exercise the optional parallel
    // reader. Test corruption at the very end as well as concatenation.
    {
        const std::string sequence((5u<<20)+123,'T');
        const std::string body=">first\n"+sequence+"\n";
        const auto stored=[&] {
            auto file=gzopen(a.c_str(),"wb0");
            check(file && gzwrite(file,body.data(),body.size())==int(body.size()) &&
                  gzclose(file)==Z_OK,"write stored gzip");
        };
        const auto corrupt=[&](int offset) {
            std::fstream file(a,std::ios::binary|std::ios::in|std::ios::out);
            file.seekg(-offset,std::ios::end);
            const char value=char(file.get()^1);
            file.seekp(-offset,std::ios::end);
            file.put(value);
        };
        InputSpec big{Layout::SE,{{{a,{}}}},{"zcat"},{}};
        stored();
        member(a,"",true);
        member(a,">next\nAC\n",true);
        {
            auto source=take(openReadSource(big));
            take(source->prepareParallel(1<<20,32));
            auto x=take(source->next(1<<20));
            check(x && x->fragments.size()==2 && x->fragments[0].mates[0]->sequence==sequence &&
                  x->fragments[1].mates[0]->sequence=="AC" && !take(source->next(1<<20)),
                  "multi-member prefix replay");
        }
        for (int offset:{4,8}) {
            stored();
            corrupt(offset);
            reject(big);
        }
        for (int cut:{1,8}) {
            stored();
            std::filesystem::resize_file(a,std::filesystem::file_size(a)-cut);
            reject(big);
        }
        stored();
        member(a,"",true);
        corrupt(8);
        reject(big);
    }
    const std::string long_read((5u<<20)+33,'A');
    member(a,">long\r\n"+long_read+"\n>empty\n>last\nT");
    auto fa=take(openReadSource({Layout::SE,{{{a,{}}}},{},{}}));
    auto batch=take(fa->next(1<<20));
    check(batch && batch->fragments.size()==3 && batch->fragments[0].mates[0]->sequence==long_read &&
          batch->fragments[1].mates[0]->sequence.empty() && batch->fragments[2].mates[0]->sequence=="T","long FASTA");
    member(a,"@x/1\r\nAC\n+\nII\n");
    member(b,"@x/2\nTG\n+\nJJ");
    member(c,"@tag\nGC\n+\nHH");
    InputSpec bc{Layout::PE,{{{a,b},c}},{"zcat"},{}};
    bc.capture_originals=true;
    bc.separators="/";
    bc.quality_shift=1;
    auto source=take(openReadSource(bc));
    auto result=take(source->next(1<<20));
    check(result && result->originals.reads.at(0)[0].header=="@x" &&
          result->originals.reads.at(0)[1].quality=="KK" &&
          result->barcodes.reads.at(0).quality=="II","tag or original read changed");
    source.reset();
    member(b,"@x\nT\n+\nI\n@y\nT\n+\nI\n");
    reject(bc);
    member(b,">x\nG\n");
    reject(bc);
    InputSpec one{Layout::SE,{{{a,{}}}},{"zcat"},{}};
    for (auto bad:{"@x\nT\n+\n","@x\nTT\n+\nI\n","@x\nTT\n*\nII\n","\n"}) {
        member(a,bad);
        reject(one);
    }
    member(a,"@x\nT\n+\nI\n");
    member(a,"@y\nC\n+\nI\n",true);
    std::filesystem::resize_file(a,std::filesystem::file_size(a)-3);
    reject(one);
    member(a,"@x\nT\n+\nI\n");
    {
        std::fstream data(a,std::ios::binary|std::ios::in|std::ios::out);
        data.seekg(-8,std::ios::end);
        const char ch=char(data.get()^1);
        data.seekp(-8,std::ios::end);
        data.put(ch);
    }
    reject(one);
    one.readMapNumber=1;
    reject(one);
    member(a,"@x\nT\n+\nI\nbad\n");
    auto prefix=take(openReadSource(one));
    check(take(prefix->next(1<<20))->fragments.size()==1 && !take(prefix->next(1<<20)),"gz limit");
}
}
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    const Path dir(argv[1]);
    std::filesystem::create_directories(dir);
    try { cases(dir); }
    catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
    std::filesystem::remove_all(dir);
}
