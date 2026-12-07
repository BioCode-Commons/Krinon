// Focused linker syscall wrappers; no production fault-injection interface.
#include "../../index/mapped_index_file.hpp"
#include "../../index/packed_suffix_array.hpp"
#include "../../index/krinon_extension.hpp"
#include <array>
#include <cstring>
#include <cstdio>
#include <sstream>
#include <iostream>
#include <vector>

using namespace krinon::star2711b;
namespace {
enum class Fault { None, InterruptedShort, Eof, ReadError, Changed, Allocate, Advice, Protect };
Fault fault=Fault::None;
unsigned reads=0, protections=0, huge_advices=0, anonymous_unmaps=0;
std::array<void*,16> anonymous_maps{};
std::filesystem::path input;
bool reference_scope=false;
void* reference_advice_address=nullptr;
std::size_t reference_advice_bytes=0;
void require(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
void clearFault(Fault next=Fault::None) { fault=next; reads=protections=huge_advices=0; }
void noLeaks() {
    for(auto* address:anonymous_maps) require(!address,"anonymous mapping leaked");
}
void writeFile(const std::vector<std::uint8_t>& bytes) {
    std::ofstream out(input,std::ios::binary|std::ios::trunc);
    out.write(reinterpret_cast<const char*>(bytes.data()),bytes.size());
    require(bool(out),"fixture write failed");
}
template<class T> T checked(Result<T> result) {
    if(const auto* error=std::get_if<Failure>(&result)) throw std::runtime_error(error->message);
    return std::get<T>(std::move(result));
}
void checkConsumers() {
    const auto directory=std::filesystem::path(input.string()+".consumers");
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() { std::error_code error; std::filesystem::remove_all(path,error); }
    } cleanup{directory};
    ::unsetenv("KRINON_INDEX_ANON_HUGE"); clearFault();
    auto bases=std::make_shared<std::vector<BaseCode>>(64);
    for(std::size_t i=0;i<bases->size();++i) (*bases)[i]=static_cast<BaseCode>(i%4);
    auto storage=std::make_shared<GenomeStorage>();
    storage->metadata={{{ChromosomeId{0},"tiny",GenomeOffset{0},64}},GenomeOffset{64},"mapping-test"};
    storage->sequence_storage=bases; storage->forward=*bases;
    auto reference=std::make_shared<GenomeReferenceData>(storage,std::vector<SjdbEntry>{},std::vector<BaseCode>{},0);
    // Native loading requests the SA prefix plus its real following guard bytes.
    SuffixArrayIndexBackend core({},false);
    const SearchIndexRequest core_request{"krinon-sa",directory/"index.sa",
        BackendOptions{"krinon-sa-v3",3,{{"genomeSAindexNbases",{},{"2"},"test"}}}};
    const auto built_core=checked(core.build(core_request,reference));
    KrinonExtensionBackend extension({2,2});
    const IndexExtensionRequest extension_request{std::string(krinon_search_extension_id),directory/"search.ext",{}};
    const auto built_extension=checked(extension.build(extension_request,built_core,reference));
    require(std::holds_alternative<std::monostate>(extension.save(*built_extension,extension_request.artifact)),
            "extension fixture save failed");
    const auto check_failure=[&](auto&& load,Fault injected) {
        clearFault(injected); const auto unmaps=anonymous_unmaps;
        // Exceptions escaping either real consumer are test failures, not an
        // acceptable substitute for the existing structured Failure contract.
        const auto result=[&] {
            try { return load(); }
            catch(const std::exception&) { throw std::runtime_error("consumer let copy failure escape"); }
        }();
        const auto* error=std::get_if<Failure>(&result);
        const auto reason=injected==Fault::ReadError ? "index mapping pread" : "index mapping premature_eof";
        require(error && error->kind==ErrorKind::Index && error->message.find(reason)!=std::string::npos,
                "consumer lost structured fatal error or succeeded through stream fallback");
        require(reads==1 && huge_advices==1 && protections==0 && anonymous_unmaps==unmaps+1,
                "consumer did not fail during copy and clean its anonymous mapping");
        noLeaks();
    };
    for(const bool anonymous:{false,true}) {
        ::setenv("KRINON_INDEX_ANON_HUGE",anonymous?"1":"0",1);
        clearFault();
        {
            const auto loaded=checked(core.load(core_request,reference));
            const auto& expected=static_cast<const SuffixArrayIndex&>(*built_core).suffixArray();
            const auto& actual=static_cast<const SuffixArrayIndex&>(*loaded).suffixArray();
            require(actual.size()==expected.size(),"core consumer size changed");
            for(std::size_t rank=0;rank<expected.size();++rank)
                require(actual[rank]==expected[rank],"core consumer bytes changed");
            require(huge_advices==unsigned(anonymous) && protections==unsigned(anonymous) && bool(reads)==anonymous,
                    "core consumer did not exercise requested mode");
        }
        noLeaks(); clearFault();
        {
            const auto loaded=checked(extension.load(extension_request,built_core,reference));
            const auto& expected=static_cast<const KrinonSearchExtension&>(*built_extension);
            const auto& actual=static_cast<const KrinonSearchExtension&>(*loaded);
            for(std::uint64_t code=0;code<16;++code) {
                const auto a=expected.bucket(code),b=actual.bucket(code);
                require(a.begin==b.begin && a.end==b.end && expected.presentPrefix(code)==actual.presentPrefix(code),
                        "extension consumer directory changed");
                for(unsigned sample=0;sample<2;++sample)
                    require(expected.sample(code,sample)==actual.sample(code,sample),"extension consumer sample changed");
            }
            require(expected.lcp().size()==actual.lcp().size() &&
                    std::equal(expected.lcp().begin(),expected.lcp().end(),actual.lcp().begin()),
                    "extension consumer LCP changed");
            require(huge_advices==unsigned(anonymous) && protections==unsigned(anonymous) && bool(reads)==anonymous,
                    "extension consumer did not exercise requested mode");
        }
        noLeaks();
        if(anonymous) for(const auto injected:{Fault::ReadError,Fault::Eof}) {
            check_failure([&] { return core.load(core_request,reference); },injected);
            check_failure([&] { return extension.load(extension_request,built_core,reference); },injected);
        }
    }
    ::unsetenv("KRINON_INDEX_ANON_HUGE"); clearFault();
}
struct ReferenceLoadScope {
    bool had_env;
    std::string old_env;
    Fault old_fault=fault;
    unsigned old_reads=reads,old_protections=protections,old_advices=huge_advices;
    FILE* log=nullptr;
    int saved_stderr=-1;
    ReferenceLoadScope(const char* option,Fault injected) {
        const auto* old=std::getenv("KRINON_INDEX_ANON_HUGE");
        had_env=old!=nullptr; if(old) old_env=old;
        if(option) ::setenv("KRINON_INDEX_ANON_HUGE",option,1);
        else ::unsetenv("KRINON_INDEX_ANON_HUGE");
        clearFault(injected); reference_scope=true;
        reference_advice_address=nullptr; reference_advice_bytes=0;
        std::fflush(stderr); log=std::tmpfile(); saved_stderr=::dup(STDERR_FILENO);
        require(log && saved_stderr>=0 && ::dup2(::fileno(log),STDERR_FILENO)>=0,"reference log capture failed");
    }
    std::string text() {
        std::fflush(stderr); std::rewind(log);
        std::string result; std::array<char,1024> bytes;
        while(const auto count=std::fread(bytes.data(),1,bytes.size(),log)) result.append(bytes.data(),count);
        require(!std::ferror(log),"reference log capture read failed"); return result;
    }
    ~ReferenceLoadScope() {
        std::fflush(stderr); ::dup2(saved_stderr,STDERR_FILENO); ::close(saved_stderr); std::fclose(log);
        reference_scope=false; reference_advice_address=nullptr; reference_advice_bytes=0;
        fault=old_fault; reads=old_reads; protections=old_protections; huge_advices=old_advices;
        if(had_env) ::setenv("KRINON_INDEX_ANON_HUGE",old_env.c_str(),1);
        else ::unsetenv("KRINON_INDEX_ANON_HUGE");
    }
};
void checkReferenceLoader() {
    const auto directory=std::filesystem::path(input.string()+".reference");
    struct Cleanup { std::filesystem::path path;
        ~Cleanup() { std::error_code error; std::filesystem::remove_all(path,error); }
    } cleanup{directory};
    const auto page=static_cast<std::size_t>(::sysconf(_SC_PAGESIZE));
    require(page>121,"reference fixture requires room for sub-page case");
    const auto fileBytes=[](const std::filesystem::path& path) {
        std::ifstream in(path,std::ios::binary);
        require(bool(in),"reference fixture read failed");
        return std::vector<char>(std::istreambuf_iterator<char>(in),{});
    };
    for(const auto size:{std::size_t{64},3*page+13}) {
        auto bases=std::make_shared<std::vector<BaseCode>>(size);
        for(std::size_t i=0;i<size;++i) (*bases)[i]=BaseCode((i*17+i/7)%5);
        (*bases)[24]=BaseCode::G; (*bases)[25]=BaseCode::T;
        (*bases)[46]=BaseCode::A; (*bases)[47]=BaseCode::G;
        auto storage=std::make_shared<GenomeStorage>(); storage->chromosome_bin_bits=8;
        storage->metadata={{{ChromosomeId{0},"fixture",GenomeOffset{0},size}},
            GenomeOffset{size},"star2711b-padded-bin-8"};
        storage->sequence_storage=bases; storage->forward=*bases;
        std::vector<SjdbEntry> junctions{{{0},{{24},{48}},{{24},{48}},Strand::Plus,Motif::GT_AG,0,0,{16},{48}}};
        std::vector<BaseCode> synthetic(bases->begin()+16,bases->begin()+24);
        synthetic.insert(synthetic.end(),bases->begin()+48,bases->begin()+56);
        synthetic.push_back(BaseCode::GenomePadding);
        auto expected=std::make_shared<GenomeReferenceData>(storage,junctions,synthetic,8);
        checked(saveGenomeReference(*expected,directory));
        const auto original=fileBytes(directory/"reference.bin");
        const auto compare=[&](const GenomeReferenceData& actual) {
            const auto& owner=*actual.storage().sequence_storage;
            const auto& wanted=*expected->storage().sequence_storage;
            require(owner==wanted && owner.capacity()>=owner.size(),"reference guarded owner changed");
            require(actual.storage().forward.size()==size && actual.synthetic().size()==synthetic.size() &&
                std::equal(actual.storage().forward.begin(),actual.storage().forward.end(),bases->begin()) &&
                std::equal(actual.synthetic().begin(),actual.synthetic().end(),synthetic.begin()),"reference sequence views changed");
            require(actual.storage().forward.data()==owner.data()+20 && actual.starGenome().data()==owner.data()+20 &&
                actual.synthetic().data()==owner.data()+20+size && actual.starGenome().size()==size+synthetic.size(),
                "reference views lost shared owner layout");
            const auto& a=actual.storage().metadata; const auto& b=expected->storage().metadata;
            require(a.chromosomes.size()==1 && a.chromosomes[0].id.value==b.chromosomes[0].id.value &&
                a.chromosomes[0].name==b.chromosomes[0].name && a.chromosomes[0].start.value==b.chromosomes[0].start.value &&
                a.chromosomes[0].length==b.chromosomes[0].length && a.real_genome_end.value==b.real_genome_end.value &&
                a.coordinate_schema==b.coordinate_schema && actual.storage().chromosome_bin_bits==8 &&
                actual.semanticId()==expected->semanticId() && actual.sjdbOverhang()==8,"reference metadata/semantic identity changed");
            require(actual.junctions().size()==1,"reference junction count changed");
            const auto& j=actual.junctions()[0]; const auto& k=junctions[0];
            require(j.id.value==k.id.value && j.lookup_intron.begin.value==k.lookup_intron.begin.value && j.lookup_intron.end.value==k.lookup_intron.end.value &&
                j.reported_intron.begin.value==k.reported_intron.begin.value && j.reported_intron.end.value==k.reported_intron.end.value &&
                j.strand==k.strand && j.motif==k.motif && j.shift_left==k.shift_left && j.shift_right==k.shift_right &&
                j.donor_sequence_begin.value==k.donor_sequence_begin.value && j.acceptor_sequence_begin.value==k.acceptor_sequence_begin.value,
                "reference junction metadata changed");
            const auto view=actual.view();
            require(view.metadata==&a && view.sequence==static_cast<const IReferenceSequence*>(&actual) &&
                view.junctions.entries.data()==actual.junctions().data(),"reference lease/view pointers changed");
        };
        for(const char* option:{static_cast<const char*>(nullptr),"","0","true","01","1"})
            for(const auto injected:{Fault::None,Fault::Advice}) {
                std::shared_ptr<const GenomeReferenceData> loaded;
                {
                    ReferenceLoadScope scope(option,injected);
                    loaded=checked(loadGenomeReference(directory)); compare(*loaded);
                    const auto& owner=*loaded->storage().sequence_storage;
                    const auto begin=reinterpret_cast<std::uintptr_t>(owner.data());
                    const auto end=begin+owner.size();
                    auto aligned=begin; while(aligned<end && aligned%page) ++aligned;
                    std::size_t length=0;
                    while(length<=end-aligned && page<=end-aligned-length) length+=page;
                    const bool enabled=option && std::string_view(option)=="1";
                    require(huge_advices==unsigned(enabled && length!=0),"reference advice call count changed");
                    if(enabled && length) require(reference_advice_address==reinterpret_cast<void*>(aligned) &&
                        reference_advice_bytes==length && aligned%page==0 && aligned+length<=end,
                        "reference advice escaped owner or changed range");
                    const auto log=scope.text();
                    if(!enabled) require(log.empty(),"reference default emitted advice logs");
                    else {
                        std::istringstream lines(log); std::string line; unsigned phase=0;
                        while(std::getline(lines,line)) {
                            require(line.starts_with("reference_genome_advice "),"reference logged wrong prefix");
                            require(line.find(phase==0?"phase=before_init ":"phase=ready ")!=std::string::npos,
                                    "reference log phases changed");
                            const auto number=[&](const char* field) {
                                const auto pos=line.find(field); require(pos!=std::string::npos,"missing reference range field");
                                return std::stoull(line.substr(pos+std::strlen(field)));
                            };
                            require(number("buffer_begin=")==begin && number("buffer_bytes=")==owner.size(),
                                    "bootstrap pointer moved before resize/load completed");
                            const auto outcome=length==0?"outcome=skipped":injected==Fault::Advice?"outcome=fallback":"outcome=advised";
                            require(line.find(outcome)!=std::string::npos,"reference advice outcome changed"); ++phase;
                        }
                        require(phase==2,"reference did not emit exactly two phases");
                    }
                }
                checked(saveGenomeReference(*loaded,directory/"roundtrip"));
                require(fileBytes(directory/"roundtrip/reference.bin")==original,"reference save roundtrip changed bytes");
                { ReferenceLoadScope scope("0",Fault::None);
                  const auto reloaded=checked(loadGenomeReference(directory/"roundtrip")); compare(*reloaded); }
                auto lease=loaded->storageLease();
                auto pinned=checked(loaded->pin({{2},{12}}));
                std::weak_ptr<const GenomeReferenceData> lifetime=loaded;
                loaded.reset(); require(!lifetime.expired() && pinned.bases.data()==lease->forward.data()+2,
                                        "reference pin lost owner after caller release");
                pinned.lease.reset(); require(lifetime.expired(),"reference pin retained stale owner");
                require(std::equal(lease->forward.begin(),lease->forward.end(),bases->begin()),"storage lease lost bytes");
            }
        // Same original error contract OFF/ON, including a failure after before_init.
        for(unsigned damage=0;damage<3;++damage) {
            auto broken=original;
            if(damage==0) broken[0]='X';
            else if(damage==1) broken.resize(broken.size()-1);
            else broken[48+4+std::string("fixture").size()+16+size+40]=char(255); // junction strand
            { std::ofstream out(directory/"reference.bin",std::ios::binary|std::ios::trunc);
              out.write(broken.data(),broken.size()); }
            std::optional<Failure> previous;
            for(const char* option:{"0","1"}) {
                ReferenceLoadScope scope(option,Fault::None);
                const auto result=loadGenomeReference(directory); const auto* error=std::get_if<Failure>(&result);
                require(error && error->kind==ErrorKind::Index && error->stage==Stage::Reference,
                        "reference invalid file lost structured failure");
                if(previous) require(error->kind==previous->kind && error->stage==previous->stage &&
                    error->message==previous->message,"reference hint changed load error");
                previous=*error;
                require(scope.text().find("phase=ready")==std::string::npos,"failed reference load logged ready");
            }
        }
    }
}

}
extern "C" void* __real_mmap(void*,size_t,int,int,int,off_t);
extern "C" int __real_munmap(void*,size_t);
extern "C" int __real_madvise(void*,size_t,int);
extern "C" int __real_mprotect(void*,size_t,int);
extern "C" ssize_t __real_pread(int,void*,size_t,off_t);
extern "C" void* __wrap_mmap(void* address,size_t size,int prot,int flags,int fd,off_t offset) {
    if((flags&MAP_ANONYMOUS) && fault==Fault::Allocate) { errno=ENOMEM; return MAP_FAILED; }
    auto* result=__real_mmap(address,size,prot,flags,fd,offset);
    if((flags&MAP_ANONYMOUS) && result!=MAP_FAILED) {
        for(auto& entry:anonymous_maps) if(!entry) { entry=result; return result; }
        std::abort();
    }
    return result;
}
extern "C" int __wrap_munmap(void* address,size_t size) {
    for(auto& entry:anonymous_maps) if(entry==address) { entry=nullptr; ++anonymous_unmaps; break; }
    return __real_munmap(address,size);
}
extern "C" int __wrap_madvise(void* address,size_t size,int advice) {
    if(advice==MADV_HUGEPAGE) {
        if(reference_scope) { reference_advice_address=address; reference_advice_bytes=size; }
        ++huge_advices;
        if(fault==Fault::Advice) { errno=EINVAL; return -1; }
    }
    return __real_madvise(address,size,advice);
}
extern "C" int __wrap_mprotect(void* address,size_t size,int prot) {
    ++protections;
    require(prot==PROT_READ,"anonymous copy was not protected read-only");
    if(fault==Fault::Protect) { errno=EACCES; return -1; }
    return __real_mprotect(address,size,prot);
}
extern "C" ssize_t __wrap_pread(int fd,void* data,size_t size,off_t offset) {
    const auto call=reads++;
    require(huge_advices==1,"copy preceded huge-page advice");
    if(fault==Fault::Eof) return 0;
    if(fault==Fault::ReadError) { errno=EIO; return -1; }
    if(fault==Fault::InterruptedShort) {
        if(call==0) { errno=EINTR; return -1; }
        size=std::min(size,size_t{7});
    }
    const auto count=__real_pread(fd,data,size,offset);
    if(fault==Fault::Changed && call==0) {
        struct stat st{}; require(::fstat(fd,&st)==0,"fixture fstat failed");
        // A deterministic same-size identity change, without a racing thread.
        const timespec times[]{st.st_atim,{st.st_mtim.tv_sec+1,st.st_mtim.tv_nsec}};
        require(::utimensat(AT_FDCWD,input.c_str(),times,0)==0,"fixture mutation failed");
    }
    return count;
}
int main() {
    char name[]="/tmp/krinon-mapping-XXXXXX";
    const int created=::mkstemp(name);
    if(created<0) return 2;
    ::close(created); input=name;
    try {
        const auto page=static_cast<std::size_t>(::sysconf(_SC_PAGESIZE));
        for(const auto length:{page-1,page,page+1}) {
            std::vector<std::uint8_t> bytes(length);
            for(std::size_t i=0;i<length;++i) bytes[i]=1+i%251;
            writeFile(bytes);
            for(const char* option:{"0","true","1"}) {
                ::setenv("KRINON_INDEX_ANON_HUGE",option,1);
                for(const auto requested:{page-13,length,length+7}) {
                    clearFault();
                    auto map=MappedIndexFile::open(input,length,requested);
                    const bool anonymous=std::string_view(option)=="1";
                    // File mmap cannot expose a whole page past EOF; owned
                    // caller buffers remain the safe default fallback there.
                    if(!anonymous && (requested-1)/page >= (length+page-1)/page) {
                        require(!map,"file mapping exposed a guard-only page"); continue;
                    }
                    require(map && map->anonymous==anonymous,"wrong mapping mode");
                    require(map->size==requested,"mapping length changed");
                    const auto copied=std::min(length,requested);
                    require(std::memcmp(map->data,bytes.data(),copied)==0,"prefix/exact bytes changed");
                    for(auto i=copied;i<requested;++i) require(map->data[i]==0,"EOF guard not zero");
                    if(anonymous) {
                        require(protections==1 && huge_advices==1,"anonymous preparation missing");
                        map->ready(0);
                        require(std::memcmp(map->data,bytes.data(),copied)==0,"ready discarded anonymous bytes");
                    }
                }
                noLeaks();
            }
        }
        ::unsetenv("KRINON_INDEX_ANON_HUGE"); clearFault();
        { auto map=MappedIndexFile::open(input,page+1); require(map && !map->anonymous && !reads,"default is not file mapping"); }
        ::setenv("KRINON_INDEX_ANON_HUGE","1",1);
        auto packed=PackedSuffixArray::zeroed(3,33);
        const std::array<std::uint64_t,3> values{7,0x100000001ULL,0x1ffffffffULL};
        for(std::size_t i=0;i<values.size();++i) packed.set(i,values[i]);
        const auto payload=packed.packedBytes();
        std::vector<std::uint8_t> bytes(payload.begin(),payload.end());
        bytes.insert(bytes.end(),17,0xd3); writeFile(bytes); clearFault();
        {
            auto map=MappedIndexFile::open(input,bytes.size(),payload.size()+7);
            require(map && map->anonymous,"packed view anonymous mapping failed");
            for(auto i=payload.size();i<map->size;++i) require(map->data[i]==0xd3,"following metadata guard was zeroed");
            auto view=PackedSuffixArray::fromView(33,3,{map->data,map->size},map);
            std::weak_ptr<MappedIndexFile> lifetime=map; map.reset();
            require(!lifetime.expired(),"caller release lost lease");
            auto reader=view.reader<33>(0);
            for(std::size_t i=0;i<values.size();++i)
                require(view[i]==values[i] && reader.next()==values[i],"last packed word changed");
            view={}; require(lifetime.expired(),"packed view retained stale lease");
        }
        noLeaks();
        for(auto next:{Fault::InterruptedShort,Fault::Allocate,Fault::Advice,Fault::Protect}) {
            clearFault(next); const auto unmaps=anonymous_unmaps;
            { auto map=MappedIndexFile::open(input,bytes.size());
              require(map && std::memcmp(map->data,bytes.data(),bytes.size())==0,"retry/fallback changed bytes");
              require(map->anonymous==(next==Fault::InterruptedShort),"recoverable failure did not fall back"); }
            if(next==Fault::InterruptedShort) require(reads>2,"short/EINTR retries not exercised");
            require(anonymous_unmaps==unmaps+(next==Fault::Allocate?0:1),"attempt not unmapped exactly once");
            noLeaks();
        }
        for(auto next:{Fault::Eof,Fault::ReadError,Fault::Changed}) {
            clearFault(next); bool failed=false;
            try { (void)MappedIndexFile::open(input,bytes.size()); }
            catch(const IndexMappingError& e) {
                failed=true;
                const std::string_view message=e.what();
                require(message.find(next==Fault::Eof?"premature_eof":next==Fault::ReadError?"pread":"identity_changed")!=message.npos,
                        "fatal failure classification changed");
            }
            require(failed,"copy/identity failure silently fell back"); noLeaks();
        }
        clearFault();
        for(const auto sizes:{std::pair{bytes.size()+1,std::uint64_t{0}},
                              std::pair{bytes.size(),std::uint64_t(bytes.size()+8)},
                              std::pair{bytes.size(),UINT64_MAX}}) {
            bool failed=false;
            try { (void)MappedIndexFile::open(input,sizes.first,sizes.second); }
            catch(const IndexMappingError&) { failed=true; }
            require(failed,"invalid size/range accepted"); noLeaks();
        }
        ::unsetenv("KRINON_INDEX_ANON_HUGE");
        require(!MappedIndexFile::open(input,bytes.size()+1),"default size validation changed");
        checkConsumers();
        checkReferenceLoader();
        std::filesystem::remove(input);
        return 0;
    } catch(const std::exception& error) {
        std::filesystem::remove(input); std::cerr<<error.what()<<'\n'; return 1;
    }
}
