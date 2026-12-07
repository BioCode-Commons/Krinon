#include "../../runtime/reference_service.hpp"
#include "../../seed_search/krinon_search.hpp"
#include "../../seed_search/star_search.hpp"
#include "../../seed_search/krinon_tail_search.hpp"
#include "../../runtime/mapping_backends.hpp"
#include "../../index/physical_sequence.hpp"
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
namespace krinon::star2711b {
struct KrinonTailSearchTestAccess {
    static auto match(const KrinonTailSeedSearch& search,std::span<const BaseCode> query) {
        const auto result=search.longest(query);
        return std::array<std::uint64_t,3>{result.length,result.suffixes.begin,result.suffixes.end};
    }
};
}
using namespace krinon::star2711b;
namespace {
template<class T> T checked(Result<T> result) {
    if (const auto* failure=std::get_if<Failure>(&result)) throw std::runtime_error(failure->message);
    return std::get<T>(std::move(result));
}
std::string snapshot(const SuffixSeedSearchResult& result, std::uint64_t cap) {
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
        for (const auto& p:direction) { out<<p.length<<','<<p.end-p.begin<<','; if(p.end-p.begin<=cap)out<<p.begin<<','<<p.end;out<<';'; }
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
void compare(const KrinonSeedSearch& old,const KrinonTailSeedSearch& packed,
    const MappingRead& input,SuffixSeedSearchResult& wanted,SuffixSeedSearchResult& actual,std::uint64_t cap) {
    const auto a=old.search(input,wanted),b=packed.search(input,actual);
    if (statusText(a)!=statusText(b) || snapshot(wanted,cap)!=snapshot(actual,cap))
        throw std::runtime_error("native tail8 difference read="+std::to_string(input.fragment.ordinal)+
            " old="+statusText(a)+" packed="+statusText(b)+"\nold="+snapshot(wanted,cap)+"\npacked="+snapshot(actual,cap));
}
struct Fixture {
    std::shared_ptr<const GenomeReferenceData> reference;
    std::shared_ptr<const SuffixArrayIndex> index;
    std::shared_ptr<const KrinonSearchExtension> extension;
    std::shared_ptr<const KrinonTailExtension> tail;
    std::filesystem::path directory;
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
    KrinonExtensionBackend extensions({k,16});
    auto extension=std::static_pointer_cast<const KrinonSearchExtension>(checked(extensions.build({},index,reference)));
    const auto legacy=directory/krinon_search_extension_file;
    if(std::holds_alternative<Failure>(extensions.save(*extension,legacy)))throw std::runtime_error("save old failed");
    KrinonTailExtensionBackend tails;
    const auto target=directory/krinon_tail_extension_file;
    const auto converted=tails.convert(legacy,target,index,reference,3);
    if(auto* error=std::get_if<Failure>(&converted))throw std::runtime_error(error->message);
    auto tail=std::static_pointer_cast<const KrinonTailExtension>(checked(tails.load({"",target,{}},index,reference)));
    if(!std::holds_alternative<Failure>(tails.convert(legacy,target,index,reference)))throw std::runtime_error("overwrite accepted");
    const auto physical=makeStarPhysicalSequence(*reference,0);
    std::vector<bool> used(index->suffixArray().size());
    for(std::uint64_t code=0;code<(1ULL<<(2*k));++code) {
        const auto e=extension->entry(code),t=tail->entry(code);
        if(e.begin!=t.begin || e.count!=t.count || e.prefix!=t.prefix)throw std::runtime_error("directory roundtrip differs");
        std::uint32_t previous=0;
        for(auto rank=e.begin;rank<e.begin+e.count;++rank) {
            used[rank]=true;
            const auto suffix=suffixText(*reference,index->suffixArray()[rank]);
            std::uint16_t expected=0;bool stopped=false;
            for(unsigned i=0;i<8;++i) {const auto c=suffix[k+i];stopped|=c>=4;expected=(expected<<2)|(stopped?3:c);}
            if(tail->key(rank)!=expected || (rank!=e.begin && expected<previous))throw std::runtime_error("key encoding/monotonicity differs");
            previous=expected;
        }
        if(e.count>16)for(unsigned i=0;i<16;++i) {
            const auto start=index->suffixArray()[e.begin+i*e.count/16]+k;
            if(detail::saturatedTail(physical.data()+start,physical.size()-start,16)!=extension->sample(code,i))
                throw std::runtime_error("reconstructed sample differs");
        }
    }
    for(std::uint64_t rank=0;rank<used.size();++rank)if(!used[rank] && tail->key(rank))throw std::runtime_error("unused key not zero");
    if(!std::equal(extension->lcp().begin(),extension->lcp().end(),tail->lcp().begin()))throw std::runtime_error("LCP differs");
    // Validate malformed files without allocating based on their dimensions.
    std::ifstream stream(target,std::ios::binary);std::string bytes((std::istreambuf_iterator<char>(stream)),{});
    const auto bad=directory/"bad.ext";
    const auto reject=[&](std::string data) {
        {std::ofstream out(bad,std::ios::binary);out.write(data.data(),data.size());}
        if(!std::holds_alternative<Failure>(tails.load({"",bad,{}},index,reference)))throw std::runtime_error("malformed tail8 accepted");
    };
    for(auto size:{std::size_t(0),std::size_t(8),std::size_t(28),bytes.size()-1})reject(bytes.substr(0,size));
    auto altered=bytes;altered[12]=0;reject(altered);
    altered=bytes;altered[20]=2;reject(altered);
    // First identity is length+64 bytes; the next string is core identity.
    altered=bytes;altered[96]^=1;reject(altered);
    reject(bytes+"extra");
    // Locate directory after four bounded length-prefixed identities.
    std::size_t cursor=24;
    const auto number=[&](unsigned n) {std::uint64_t value=0;for(unsigned i=0;i<n;++i)value|=std::uint64_t(static_cast<unsigned char>(bytes[cursor++]))<<(8*i);return value;};
    for(unsigned i=0;i<4;++i){const auto n=number(4);cursor+=n;}
    cursor+=20;altered=bytes;altered[cursor]=(altered[cursor]&0xf0)|15;reject(altered);
    // Unsupported old format/sample geometry is rejected before producing output.
    std::ifstream oldstream(legacy,std::ios::binary);std::string oldbytes((std::istreambuf_iterator<char>(oldstream)),{});
    for(unsigned field:{8u,16u}) {
        auto badold=oldbytes;badold[field]=1;
        {std::ofstream out(bad,std::ios::binary);out.write(badold.data(),badold.size());}
        if(!std::holds_alternative<Failure>(tails.convert(bad,directory/"rejected.ext",index,reference)))
            throw std::runtime_error("unsupported legacy conversion accepted");
    }
    return {reference,index,extension,tail,directory};
}
void factory(const Fixture& f,SeedConfig config) {
    auto plan=std::make_shared<SeedSearchPlan>(SeedSearchPlan{
        {SeedContract::Star2711bEquivalent,HitOrder::Star2711b,true,true,true,1,std::string(star_seed_search_domain)}, {},config,{}});
    for(const auto* mode:{"legacy","tail8","invalid",""}) {
        ::setenv("KRINON_SEED_LOOKUP",mode,1);::setenv("KRINON_SEED_GENOME","byte",1);
        auto result=bindSeedBackend("krinon",f.directory,f.index,f.reference,plan);
        if(std::string_view(mode)=="invalid" || !*mode) {
            if(!std::holds_alternative<Failure>(result))throw std::runtime_error("invalid lookup accepted");
        }else checked(result);
    }
    ::setenv("KRINON_SEED_LOOKUP","tail8",1);::setenv("KRINON_SEED_GENOME","packed3",1);
    if(!std::holds_alternative<Failure>(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan)))
        throw std::runtime_error("tail8/packed3 accepted");
    ::setenv("KRINON_SEED_GENOME","byte",1);plan->compatibility_policy.seedSearchLmax=37;
    const auto artifact=f.directory/krinon_tail_extension_file, hidden=f.directory/"tail.hidden";
    std::filesystem::rename(artifact,hidden);
    checked(bindSeedBackend("krinon",f.directory,f.index,f.reference,plan)); // Must load only old extension.
    std::filesystem::rename(hidden,artifact);
    plan->compatibility_policy.seedSearchLmax=0;
    for(const auto* mode:{"baseline","key-prefix","invalid",""}) {
        ::setenv("KRINON_TAIL_COMPARE",mode,1);
        const auto result=bindSeedBackend("krinon",f.directory,f.index,f.reference,plan);
        if(std::string_view(mode)=="invalid" || !*mode) {
            const auto* failure=std::get_if<Failure>(&result);
            if(!failure || failure->kind!=ErrorKind::Config)throw std::runtime_error("invalid tail comparison accepted");
        }else checked(result);
    }
    ::unsetenv("KRINON_TAIL_COMPARE");
    ::unsetenv("KRINON_SEED_LOOKUP");::unsetenv("KRINON_SEED_GENOME");
}
void candidateOracle() {
    std::mt19937 rng(91231);
    std::uint64_t cases=0,fast=0,collisions=0,absent=0;
    for(const auto count:{2u,16u,17u,257u}) {
        std::vector<std::array<std::uint8_t,12>> texts(count);
        for(auto& text:texts)for(auto& base:text)base=rng()%6;
        texts[0].fill(3);texts[1].fill(3);texts[1][7]=4;
        std::sort(texts.begin(),texts.end());
        std::vector<std::uint16_t> keys;
        for(const auto& text:texts) {
            std::uint16_t key=0;bool stop=false;
            for(unsigned i=0;i<8;++i) {stop|=text[i]>=4;key=(key<<2)|(stop?3:text[i]);}
            keys.push_back(key);
            if(key!=detail::saturatedTail(text.data(),text.size(),8))throw std::runtime_error("independent encoding differs");
        }
        if(!std::is_sorted(keys.begin(),keys.end()))throw std::runtime_error("key ordering differs");
        for(unsigned length=1;length<=8;++length)for(unsigned code=0;code<(1u<<(2*length));++code) {
            std::array<std::uint8_t,12> query{};
            for(unsigned i=0;i<length;++i)query[i]=(code>>(2*(length-i-1)))&3;
            for(unsigned i=length;i<query.size();++i)query[i]=rng()%4;
            const auto shift=2*(8-length),low=code<<shift,high=low|((1u<<shift)-1);
            std::uint64_t probes=0;
            const auto bounds=detail::tailKeyInterval(0,keys.size(),low,high,[&](std::uint64_t rank){++probes;return keys[rank];});
            const auto expected_first=std::lower_bound(keys.begin(),keys.end(),low)-keys.begin();
            const auto expected_last=std::upper_bound(keys.begin(),keys.end(),high)-keys.begin();
            if(bounds.begin!=std::uint64_t(expected_first) || bounds.end!=std::uint64_t(expected_last))
                throw std::runtime_error("tail key interval differs from independent bounds");
            const auto first=bounds.begin ? bounds.begin-1:0;
            const auto last=bounds.end<keys.size() ? bounds.end+1:keys.size();
            const auto match=[&](std::uint64_t rank,unsigned limit) {
                unsigned n=0;while(n<limit && texts[rank][n]==query[n])++n;return n;
            };
            // Short queries use a range of possible full keys. Full keys also
            // exercise queries that continue beyond eight bases.
            const auto limit=length==8 ? 12u:length;
            unsigned all=0,narrow=0;
            for(std::uint64_t rank=0;rank<keys.size();++rank)all=std::max(all,match(rank,limit));
            for(auto rank=first;rank<last;++rank)narrow=std::max(narrow,match(rank,limit));
            if(all!=narrow)throw std::runtime_error("conservative neighbours missed best byte length");
            if(bounds.begin==bounds.end)++absent;
            if(bounds.end==bounds.begin+1) {
                const auto matched=match(bounds.begin,limit);
                if(matched>=length) {
                    ++fast;
                    if(matched!=all)throw std::runtime_error("unique proof differs from conservative oracle");
                    for(std::uint64_t rank=0;rank<keys.size();++rank)if(rank!=bounds.begin && match(rank,limit)>=length)
                        throw std::runtime_error("unique key neighbour reaches proof length");
                }else ++collisions;
            }
            ++cases;
        }
    }
    // Explicit T/N/padding saturation collisions and available-byte bounds.
    for(unsigned first=0;first<8;++first)for(auto noncanonical:{4u,5u,6u,255u}) {
        std::array<std::uint8_t,16> text{};text.fill(3);text[first]=noncanonical;
        if(detail::saturatedTail(text.data(),text.size(),8)!=65535 ||
           detail::saturatedTail(text.data(),first,8)!=65535)
            throw std::runtime_error("saturation boundary differs");
    }
    std::cout<<"candidate oracle="<<cases<<" unique="<<fast<<" collisions="<<collisions<<" absent="<<absent<<'\n';
}
void certificateOracle() {
    std::uint64_t cases=0;
    for(unsigned m=1;m<=8;++m)for(std::uint32_t code=0;code<(1u<<(2*m));++code) {
        std::array<std::uint8_t,8> query{};unsigned expected=0;
        for(unsigned i=0;i<m;++i) {query[i]=(code>>(2*(m-i-1)))&3;if(query[i]!=3)expected=i+1;}
        const auto cert=detail::tailPrefixCertificate(code,m);
        if(cert!=expected)throw std::runtime_error("certificate differs from independent last-non-T scan");
        for(unsigned stop=0;stop<=m;++stop)for(unsigned noncanonical:{4u,5u,6u,255u}) {
            auto text=query;if(stop<m)text[stop]=noncanonical;
            std::uint32_t saturated=0;bool ended=false;
            for(unsigned i=0;i<m;++i) {ended|=text[i]>=4;saturated=(saturated<<2)|(ended?3:text[i]);}
            if(saturated==code) {
                for(unsigned i=0;i<cert;++i)if(text[i]!=query[i] || text[i]>=4)
                    throw std::runtime_error("certificate covers noncanonical or unequal reference");
                if(stop<cert)throw std::runtime_error("noncanonical before certificate retained key");
            }else if(stop>=cert)throw std::runtime_error("trailing-T saturation changed prefix key");
            ++cases;
        }
    }
    std::cout<<"certificate saturation oracle="<<cases<<'\n';
}
std::uint64_t directTuples(const Fixture& f,bool repeat) {
    std::uint64_t tested=0,skipped=0,fully=0;
    SeedConfig config{50,0,1.0,10000,1000,1,1,10,0};
    const auto k=f.tail->config().kmer_bases;
    // The all-A reference gives a full certified short interval far above tiny
    // caps; near its true count we check both exact-cap and cap+1 paths.
    const auto near=std::uint64_t(10030-k);
    for(auto cap:{std::uint64_t(0),std::uint64_t(1),std::uint64_t(2),std::uint64_t(16),near-1,near,std::uint64_t(100000)}) {
        config.seedMultimapNmax=cap;
        ::setenv("KRINON_TAIL_COMPARE","baseline",1);KrinonTailSeedSearch base(f.index,f.reference,f.tail,config);
        ::setenv("KRINON_TAIL_COMPARE","key-prefix",1);KrinonTailSeedSearch prefix(f.index,f.reference,f.tail,config);
        ::unsetenv("KRINON_TAIL_COMPARE");
        for(unsigned m=1;m<=8;++m)for(unsigned trailing=0;trailing<=m;++trailing)for(unsigned code:{0u,1u,2u,3u}) {
            std::vector<BaseCode> query(k+m,static_cast<BaseCode>(code));
            for(unsigned i=0;i<trailing;++i)query[k+m-1-i]=BaseCode::T;
            detail::TailSearchStatistics a,b;
            detail::tailSearchStatistics=&a;const auto expected=KrinonTailSearchTestAccess::match(base,query);
            detail::tailSearchStatistics=&b;const auto actual=KrinonTailSearchTestAccess::match(prefix,query);
            detail::tailSearchStatistics=nullptr;
            if(expected!=actual || a.key_queries!=b.key_queries || a.legacy_fallbacks!=b.legacy_fallbacks)
                throw std::runtime_error("strict longest tuple/key work differs, including filtered boundaries");
            if(repeat && code==0 && trailing==0) {
                if(b.reference_verifications!=0 || b.fully_certified_queries!=1 || b.prefix_skipped_characters!=m)
                    throw std::runtime_error("fully certified short query did not avoid actual SA/reference verification");
                if(a.reference_verifications!=1)throw std::runtime_error("baseline expected one reference verification");
                if(cap==0 && expected[2]-expected[1]!=2)throw std::runtime_error("cap zero legacy count-2 expansion changed");
            }
            skipped+=b.prefix_skipped_characters;fully+=b.fully_certified_queries;++tested;
        }
    }
    std::cout<<"strict direct tuples="<<tested<<" skipped="<<skipped<<" fully="<<fully<<'\n';return tested;
}
std::uint64_t run(const Fixture& f) {
    SeedConfig config{50,0,1.0,10000,1000,1,1,10,0};
    factory(f,config);
    std::vector<MappingRead> inputs;
    const auto add=[&](std::string query) {
        inputs.push_back(prepareSingleFastq("@packed",query,std::string(query.size(),'I'),inputs.size()).mapping.view());
    };
    for (const auto length: {0u,1u,2u,3u,4u,6u,7u,8u,9u,10u,11u,12u,14u,20u,21u,42u,63u,151u,254u,255u,256u,650u,651u,1000u}) {
        add(std::string(length,'A'));add(std::string(length,'C'));add(std::string(length,'T'));add(std::string(length,'N'));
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
    for (unsigned mode=0;mode<10;++mode) {
        auto c=config;
        if (mode<6) { c.seedSearchStartLmax=mode%2 ? 7:50;c.seedSearchLmax=(mode/2)*37; }
        if (mode==6) c.seedMultimapNmax=2;
        if (mode==7) c.seedPerReadNmax=1;
        if (mode==8) { c.seedPerReadNmax=2;c.outFilterMatchNmin=30; }
        if (mode==9) { c.seedSearchStartLmax=10;c.seedMultimapNmax=9990; }
        KrinonSeedSearch old(f.index,f.reference,f.extension,c);
        ::setenv("KRINON_TAIL_COMPARE","baseline",1);
        KrinonTailSeedSearch baseline(f.index,f.reference,f.tail,c);
        ::setenv("KRINON_TAIL_COMPARE","key-prefix",1);
        const auto packed=std::make_unique<KrinonTailSeedSearch>(f.index,f.reference,f.tail,c);
        ::unsetenv("KRINON_TAIL_COMPARE");
        SuffixSeedSearchResult wanted,actual,base_result;
        detail::TailSearchStatistics stats;
        // Exercise the profiled specialization independently of the concurrent
        // ordinary specialization below; both must deliver the same tuples.
        detail::tailSearchStatistics=&stats;
        for (const auto& input:inputs) {
            compare(old,*packed,input,wanted,actual,c.seedMultimapNmax);
            const auto expected_status=baseline.search(input,base_result);
            const auto new_status=packed->search(input,actual);
            if(statusText(expected_status)!=statusText(new_status) || snapshot(base_result,UINT64_MAX)!=snapshot(actual,UINT64_MAX))
                throw std::runtime_error("strict baseline/key-prefix result differs including filtered bounds");
            ++tested;
        }
        detail::tailSearchStatistics=nullptr;
        if(!stats.calls)throw std::runtime_error("profile specialization did not run");
        if (mode==0) {
            std::atomic<bool> failed=false;
            std::vector<std::thread> workers;
            for (unsigned worker=0;worker<4;++worker) workers.emplace_back([&] {
                SuffixSeedSearchResult a,b,cached;
                try { for (const auto& input:inputs) {
                    compare(old,*packed,input,a,b,c.seedMultimapNmax);
                    baseline.search(input,cached);
                    if(snapshot(cached,UINT64_MAX)!=snapshot(b,UINT64_MAX))throw std::runtime_error("concurrent strict tail difference");
                } }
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
        ("krinon-tail8-test-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        certificateOracle();
        candidateOracle();
        const auto k=argc>1 ? unsigned(std::stoul(argv[1])) : 4;
        const auto normal=build(directory/"normal",k,false);
        const auto repeat=build(directory/"repeat",k,true);
        const auto direct=directTuples(normal,false)+directTuples(repeat,true);
        const auto count=run(normal)+run(repeat);
        std::cout<<"total strict direct tuples="<<direct<<'\n';
        std::filesystem::remove_all(directory);
        std::cout<<count<<" native tail8 differential cases, concurrent reads, and factory selection passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<"\nartifacts: "<<directory<<'\n';return 1;
    }
}
