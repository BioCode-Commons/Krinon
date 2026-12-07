#include "../../runtime/reference_service.hpp"
#include "../../seed_search/krinon_search.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../seed_search/krinon_packed_search.hpp"
#include "../../reads/fastq_prepare.hpp"
#include "../../index/suffix_text.hpp"
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <thread>
using namespace krinon::star2711b;
namespace {
template<class T> T checked(Result<T> result) {
    if (const auto* failure=std::get_if<Failure>(&result)) throw std::runtime_error(failure->message);
    return std::get<T>(std::move(result));
}
std::string snapshot(const SuffixSeedSearchResult& result) {
    std::ostringstream out;
    const auto& c=result.counters;
    out<<result.map_marker<<':'<<c.all_alignments<<':'<<c.unique_alignments<<':'<<c.multiple_alignments
       <<':'<<c.min_multimaps<<':'<<c.min_multimap_length<<':'<<c.max_unique_length<<':'<<c.no_good_piece_length;
    for (const auto& split:result.splits)
        out<<'|'<<split.read.begin.value<<','<<split.read.end.value<<','<<unsigned(split.mate);
    for (const auto& p:result.pieces)
        out<<';'<<p.read_start<<','<<p.length<<','<<p.direction<<','<<p.multiplicity
           <<','<<p.sa_begin<<','<<p.sa_end<<','<<p.fragment;
    for (const auto& direction:result.prefixes) {
        out<<'/';
        for (const auto& p:direction) out<<p.length<<','<<p.begin<<','<<p.end<<';';
    }
    return out.str();
}
std::string statusText(const Status& status) {
    if (const auto* f=std::get_if<Failure>(&status)) {
        std::ostringstream out;
        out<<unsigned(f->kind)<<':'<<unsigned(f->stage)<<':'<<f->legacy_exit_code<<':'<<f->message;
        if (f->fragment) out<<':'<<f->fragment->file_group<<':'<<f->fragment->ordinal;
        return out.str();
    }
    return "success";
}
void compare(const KrinonSeedSearch& old,const KrinonPackedSeedSearch& packed,
    const MappingRead& input,SuffixSeedSearchResult& wanted,SuffixSeedSearchResult& actual) {
    const auto a=old.search(input,wanted),b=packed.search(input,actual);
    if (statusText(a)!=statusText(b) || snapshot(wanted)!=snapshot(actual))
        throw std::runtime_error("native packed difference read="+std::to_string(input.fragment.ordinal)+
            " old="+statusText(a)+" packed="+statusText(b)+"\nold="+snapshot(wanted)+"\npacked="+snapshot(actual));
}
struct Fixture {
    std::shared_ptr<const GenomeReferenceData> reference;
    std::shared_ptr<const SuffixArrayIndex> index;
    std::shared_ptr<const KrinonSearchExtension> extension;
};
Fixture build(const std::filesystem::path& directory,unsigned k,bool repeat) {
    GenomeReferenceService references;
    const auto fasta=directory/"genome.fa";
    std::mt19937 random(7912);
    std::string sequence(10030, 'A');
    if (!repeat) {
        for (auto& c:sequence) c="ACGT"[random()%4];
        for (unsigned i=333;i<sequence.size();i+=991) sequence[i]='N';
        sequence.replace(700,280,std::string(280,'A'));
        sequence.replace(1100,280,sequence.substr(2100,280));
    }
    std::filesystem::create_directories(directory);
    { std::ofstream out(fasta);out<<">chr1\n"<<sequence<<'\n'; }
    auto ready=checked(references.buildBase(ReferenceBuildRequest{{fasta},directory,
        BackendOptions{"krinon-reference-v1",1,{OptionProvenance{"genomeChrBinNbits",{},{"8"},"test"}}}}));
    auto reference=std::static_pointer_cast<const GenomeReferenceData>(ready.lease);
    // Nonempty synthetic sequence exercises the other two physical segments.
    std::vector<BaseCode> synthetic;
    for (unsigned i=0;i<145;++i) synthetic.push_back(static_cast<BaseCode>(i%6));
    reference=std::make_shared<GenomeReferenceData>(reference->storageLease(),std::vector<SjdbEntry>{},synthetic,16);
    SuffixArrayIndexBackend backend;
    auto index=std::static_pointer_cast<const SuffixArrayIndex>(checked(backend.build(
        {"krinon-sa",directory/"index.sa",BackendOptions{"krinon-sa-v3",3,
            {OptionProvenance{"genomeSAindexNbases",{},{"4"},"test"}}}},reference)));
    KrinonExtensionBackend extensions({k,4});
    auto extension=std::static_pointer_cast<const KrinonSearchExtension>(checked(extensions.build({},index,reference)));
    return {reference,index,extension};
}
std::unique_ptr<KrinonPackedSeedSearch> makePacked(const Fixture& f,SeedConfig config, detail::PackedPacker kernel) {
    const auto layout=detail::inspectPackedSeedText(f.reference->storage().forward,
        f.reference->synthetic(),f.index->physicalLength());
    if (!layout) throw std::runtime_error(layout.reason);
    return std::make_unique<KrinonPackedSeedSearch>(f.index,f.reference,f.extension,config,layout,kernel);
}
void factory(const Fixture& f,SeedConfig config) {
    auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{
        {SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)}, {},config,{}});
    IndexExtensionLease lease=f.extension;
    auto bundle=checked(bindIndexExtensions(f.index,f.reference,std::span(&lease,1)));
    for (const auto* setting: {static_cast<const char*>(nullptr),"byte","packed3","bad",""}) {
        if (setting) ::setenv("KRINON_SEED_GENOME",setting,1); else ::unsetenv("KRINON_SEED_GENOME");
        const auto result=makeKrinonSeedFinder(bundle,plan);
        const bool invalid=setting && std::string_view(setting)!="byte" && std::string_view(setting)!="packed3";
        if (invalid) {
            const auto* failure=std::get_if<Failure>(&result);
            if (!failure || failure->kind!=ErrorKind::Config || failure->stage!=Stage::Seed)
                throw std::runtime_error("unknown seed setting did not fail Config/Seed");
        } else {
            const auto finder=checked(result);
            if(isPacked3SuffixSeedFinder(*finder)!=(setting && std::string_view(setting)=="packed3"))
                throw std::runtime_error("actual packed3 capability differs from constructed search");
        }
    }
    for (const auto* setting : {static_cast<const char*>(nullptr),"scalar","auto","bmi2","","invalid"}) {
        ::setenv("KRINON_SEED_GENOME","packed3",1);
        if (setting) ::setenv("KRINON_PACKED_PACKER",setting,1);else ::unsetenv("KRINON_PACKED_PACKER");
        const auto result=makeKrinonSeedFinder(bundle,plan);
        const bool invalid=setting && (std::string_view(setting).empty() || std::string_view(setting)=="invalid" ||
            (std::string_view(setting)=="bmi2" && !detail::packedPackerHasBmi2()));
        if (invalid) {
            const auto* failure=std::get_if<Failure>(&result);
            if (!failure || failure->kind!=ErrorKind::Config || failure->stage!=Stage::Seed)
                throw std::runtime_error("packed packer factory accepted invalid selection");
        } else checked(result);
        ::setenv("KRINON_SEED_GENOME","byte",1);
        checked(makeKrinonSeedFinder(bundle,plan)); // Byte ignores packed-only setting.
    }
    ::unsetenv("KRINON_PACKED_PACKER");
    ::setenv("KRINON_SEED_GENOME","packed3",1);
    // Same physical geometry with a deliberately unsupported synthetic code.
    // Bind only: the unchanged byte fallback must be constructed, no packed
    // allocation/init log is emitted between these markers.
    auto synthetic=std::vector<BaseCode>(f.reference->synthetic().begin(),f.reference->synthetic().end());
    synthetic[0]=BaseCode::MateSpacer;
    auto unsupported=std::make_shared<GenomeReferenceData>(f.reference->storageLease(),std::vector<SjdbEntry>{},synthetic,16);
    bundle.reference=unsupported;
    ::setenv("KRINON_PACKED_PACKER","invalid",1); // Ignored when unsupported reference falls back to byte.
    std::cerr<<"unsupported_reference_factory_begin\n";
    if(isPacked3SuffixSeedFinder(*checked(makeKrinonSeedFinder(bundle,plan))))
        throw std::runtime_error("byte fallback advertised packed3 capability");
    std::cerr<<"unsupported_reference_factory_end\n";
    ::unsetenv("KRINON_PACKED_PACKER");
    ::unsetenv("KRINON_SEED_GENOME");
}
std::uint64_t run(const Fixture& f) {
    SeedConfig config{50,0,1.0,10000,1000,1,1,10,0};
    factory(f,config);
    std::vector<MappingRead> inputs;
    const auto add=[&](std::string query) {
        inputs.push_back(prepareSingleFastq("@packed",query,std::string(query.size(),'I'),inputs.size()).mapping.view());
    };
    for (const auto length: {0u,1u,2u,20u,21u,42u,63u,151u,254u,650u,651u,1000u}) {
        add(std::string(length,'A'));add(std::string(length,'C'));add(std::string(length,'N'));
    }
    std::string sequence;
    for (const auto code:f.reference->storage().forward) sequence+="ACGTNN"[static_cast<unsigned>(code)];
    std::mt19937 random(92712);
    for (unsigned trial=0;trial<1200;++trial) {
        const auto length=12+random()%243,offset=random()%(sequence.size()-length);
        auto query=sequence.substr(offset,length);
        if (trial%3==1) query[length/2]="ACGT"[random()%4];
        if (trial%3==2) query[length/2]='N';
        add(query);
        if (trial%3==0) {
            auto pair=preparePairedFastq("@pair/1",query,std::string(length,'I'),
                "@pair/2",sequence.substr(offset+1,length),std::string(length,'I'),inputs.size());
            inputs.push_back(pair.mapping.view());
        }
    }
    // Capped reverse searches intentionally cross N and MateSpacer; old native
    // Krinon is the oracle here because this legacy scheduling differs from STAR.
    add(std::string(60,'A')+"N"+std::string(30,'T')+"N"+std::string(60,'A'));
    for (const auto code : {6u,7u,8u,11u,255u}) {
        auto read=inputs.back();
        for (const auto direction : {0u,2u})
            read.encoded[direction][60]=static_cast<BaseCode>(code);
        inputs.push_back(std::move(read));
    }
    for (const auto physical:f.index->suffixArray()) {
        if (inputs.size()>2000) break;
        const auto suffix=suffixText(*f.reference,physical);
        std::string query;
        while (query.size()<32 && suffix[query.size()]<4) query+="ACGT"[suffix[query.size()]];
        if (query.size()<32) add(query+"ACGT");
    }
    std::uint64_t tested=0;
    std::vector<detail::PackedPacker> kernels{detail::PackedPacker::Scalar,
        std::get<detail::PackedPacker>(detail::selectPackedPacker("auto",detail::packedPackerHasBmi2()))};
    if (detail::packedPackerHasBmi2()) kernels.push_back(detail::PackedPacker::Bmi2);
    for (const auto kernel:kernels) for (unsigned mode=0;mode<10;++mode) {
        auto c=config;
        if (mode<6) { c.seedSearchStartLmax=mode%2 ? 7:50;c.seedSearchLmax=(mode/2)*37; }
        if (mode==6) c.seedMultimapNmax=2;
        if (mode==7) c.seedPerReadNmax=1;
        if (mode==8) { c.seedPerReadNmax=2;c.outFilterMatchNmin=30; }
        if (mode==9) { c.seedSearchStartLmax=10;c.seedMultimapNmax=9990; }
        KrinonSeedSearch old(f.index,f.reference,f.extension,c);
        const auto packed=makePacked(f,c,kernel);
        SuffixSeedSearchResult wanted,actual;
        for (const auto& input:inputs) { compare(old,*packed,input,wanted,actual);++tested; }
        if (mode==0) {
            std::atomic<bool> failed=false;
            std::vector<std::thread> workers;
            for (unsigned worker=0;worker<4;++worker) workers.emplace_back([&] {
                SuffixSeedSearchResult a,b;
                try { for (const auto& input:inputs) compare(old,*packed,input,a,b); }
                catch (...) { failed=true; }
            });
            for (auto& worker:workers) worker.join();
            if (failed) throw std::runtime_error("concurrent shared search differs");
        }
    }
    return tested;
}
}
int main(int argc,char** argv) {
    const auto directory=std::filesystem::temp_directory_path()/
        ("krinon-packed-test-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        const auto k=argc>1 ? unsigned(std::stoul(argv[1])) : 4;
        const auto normal=build(directory/"normal",k,false);
        const auto repeat=build(directory/"repeat",k,true);
        const auto count=run(normal)+run(repeat);
        std::filesystem::remove_all(directory);
        std::cout<<count<<" native packed differential cases, concurrent reads, and factory selection passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<"\nartifacts: "<<directory<<'\n';return 1;
    }
}
