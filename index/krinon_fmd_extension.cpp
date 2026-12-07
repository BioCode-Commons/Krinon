#include "krinon_fmd_extension.hpp"
#include "mapped_index_file.hpp"
#include "physical_sequence.hpp"
#include "../common/binary.hpp"
#include "../common/sha256.hpp"
#include <atomic>
#include <fstream>
#include <limits>
#include <mutex>
#include <sstream>
#include <thread>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/syscall.h>
#include <unistd.h>
namespace krinon::star2711b {
namespace {
Failure failure(std::string text) { return {ErrorKind::Index,Stage::Reference,{},1,std::move(text)}; }
struct File {
    int fd = -1; struct stat initial{}; std::filesystem::path path_;
    explicit File(const std::filesystem::path& path, int flags = O_RDONLY) : path_(path) {
        fd = ::open(path.c_str(), flags | O_CLOEXEC, 0600);
        if (fd < 0 || ::fstat(fd, &initial) || initial.st_size < 0) {
            if (fd >= 0) ::close(fd);
            throw std::runtime_error("cannot open FMD extension file: " + path.string());
        }
    }
    ~File() { if(fd >= 0) ::close(fd); }
    void unchanged() const {
        struct stat now{},path_now{};
        if (::stat(path_.c_str(),&path_now) || path_now.st_dev!=initial.st_dev || path_now.st_ino!=initial.st_ino || ::fstat(fd,&now) || initial.st_dev!=now.st_dev || initial.st_ino!=now.st_ino ||
            initial.st_size!=now.st_size || initial.st_mtim.tv_sec!=now.st_mtim.tv_sec ||
            initial.st_mtim.tv_nsec!=now.st_mtim.tv_nsec || initial.st_ctim.tv_sec!=now.st_ctim.tv_sec ||
            initial.st_ctim.tv_nsec!=now.st_ctim.tv_nsec)
            throw std::runtime_error("FMD extension input changed during read");
    }
    void read(std::uint64_t at, void* data, std::size_t bytes) const {
        if(at>std::uint64_t(initial.st_size) || bytes>std::uint64_t(initial.st_size)-at)
            throw std::runtime_error("truncated FMD extension section");
        auto* p=static_cast<char*>(data);
        while(bytes) {
            const auto n=::pread(fd,p,bytes,static_cast<off_t>(at));
            if(n<0 && errno==EINTR) continue;
            if(n<=0) throw std::runtime_error("cannot read FMD extension");
            p+=n;at+=n;bytes-=n;
        }
    }
    void write(std::uint64_t at, const void* data, std::size_t bytes) const {
        auto* p=static_cast<const char*>(data);
        while(bytes) {
            const auto n=::pwrite(fd,p,bytes,static_cast<off_t>(at));
            if(n<0 && errno==EINTR) continue;
            if(n<=0) throw std::runtime_error("cannot write FMD extension");
            p+=n;at+=n;bytes-=n;
        }
    }
};
std::uint64_t checkedAdd(std::uint64_t a,std::uint64_t b) {
    if(b>std::uint64_t(std::numeric_limits<off_t>::max())-a) throw std::runtime_error("FMD extension offset overflow");
    return a+b;
}
struct Cursor {
    const File& file; std::uint64_t position=0;
    std::uint64_t number(unsigned bytes) {
        std::uint8_t buffer[8];file.read(position,buffer,bytes);position+=bytes;
        std::uint64_t value=0;for(unsigned i=0;i<bytes;++i)value|=std::uint64_t(buffer[i])<<(8*i);
        return value;
    }
    std::string string(unsigned limit=256) {
        const auto n=number(4);if(n>limit)throw std::runtime_error("oversized FMD extension identity");
        std::string result(n,'\0');file.read(position,result.data(),n);position+=n;return result;
    }
    void skip(std::uint64_t bytes) {
        if(position>std::uint64_t(file.initial.st_size) || bytes>std::uint64_t(file.initial.st_size)-position)
            throw std::runtime_error("truncated FMD extension section");
        position+=bytes;
    }
};
struct Layout {
    unsigned k=0,rank_bits=0,count_bits=0;
    IndexExtensionIdentity identity;
    std::uint64_t directory=0,words=0,count=0;
};
Layout parseLegacy(const File& file) {
    Cursor c{file};char magic[8];file.read(0,magic,8);c.position=8;Layout l;
    if(std::string_view(magic,8)!="KRSEARCH" || c.number(4)!=3)throw std::runtime_error("FMD conversion requires legacy search v3");
    l.k=c.number(4);if(l.k<1 || l.k>15 || c.number(4)!=16)throw std::runtime_error("invalid FMD source k/sample width");
    for(auto* s:{&l.identity.artifact_sha256,&l.identity.core_index_sha256,&l.identity.reference_semantic_id,&l.identity.build_options_sha256})*s=c.string();
    l.rank_bits=c.number(4);l.count_bits=c.number(4);
    if(!l.rank_bits || l.rank_bits>64 || !l.count_bits || l.count_bits>64 || c.number(4)!=64)throw std::runtime_error("invalid FMD source directory widths");
    l.words=c.number(8);if(l.words!=(1ULL<<(2*l.k))*((4+l.rank_bits+l.count_bits+63)/64))throw std::runtime_error("invalid FMD source directory size");
    l.directory=c.position;c.skip(l.words*8);
    if(c.number(4)!=32 || c.number(8)!=(1ULL<<(2*l.k))*16)throw std::runtime_error("invalid FMD source samples section");
    c.skip((1ULL<<(2*l.k))*64); // Skip; never load legacy samples or LCP.
    const auto lcp=c.number(8);if(!lcp)throw std::runtime_error("invalid FMD source LCP size");l.count=lcp-1;c.skip(lcp);
    if(c.position!=std::uint64_t(file.initial.st_size))throw std::runtime_error("FMD source file size mismatch");
    return l;
}
void copy(const File& in,std::uint64_t at,const File& out,std::uint64_t destination,std::uint64_t bytes) {
    std::vector<char> buffer(1<<20);
    while(bytes) {const auto n=std::min<std::uint64_t>(bytes,buffer.size());in.read(at,buffer.data(),n);
        out.write(destination,buffer.data(),n);at+=n;destination+=n;bytes-=n;}
}
struct FmdLayout {
    unsigned k=0,rank_bits=0,count_bits=0;
    std::uint64_t count=0,physical=0,words=0,blocks=0,total=0;
    std::array<std::uint64_t,5> cumulative{};
    IndexExtensionIdentity identity;
};
constexpr std::uint64_t headerBytes=512,hashOffset=448;
FmdLayout parseFmd(const File& file) {
    if constexpr(std::endian::native!=std::endian::little)throw std::runtime_error("FMD requires little endian host");
    Cursor c{file};char magic[8];file.read(0,magic,8);c.position=8;
    if(std::string_view(magic,8)!="KRFMD001" || c.number(4)!=1)throw std::runtime_error("invalid FMD format/version");
    FmdLayout l;l.k=c.number(4);
    if(l.k<1 || l.k>15 || c.number(4)!=64 || c.number(4)!=1)throw std::runtime_error("invalid FMD k/block/alphabet policy");
    l.count=c.number(8);l.physical=c.number(8);
    for(auto& v:l.cumulative)v=c.number(8);
    if(l.cumulative[0]!=0 || l.cumulative[4]!=l.count)throw std::runtime_error("invalid FMD C boundaries");
    for(unsigned a=0;a<4;++a)if(l.cumulative[a]>l.cumulative[a+1] ||
        l.cumulative[a+1]-l.cumulative[a]!=l.cumulative[4-a]-l.cumulative[3-a])
        throw std::runtime_error("invalid FMD C order/RC symmetry");
    l.rank_bits=c.number(4);l.count_bits=c.number(4);l.words=c.number(8);
    if(!l.rank_bits || l.rank_bits>64 || !l.count_bits || l.count_bits>64 ||
       l.words!=(1ULL<<(2*l.k))*((4+l.rank_bits+l.count_bits+63)/64))throw std::runtime_error("invalid FMD directory widths/size");
    for(auto* s:{&l.identity.core_index_sha256,&l.identity.reference_semantic_id,&l.identity.build_options_sha256})*s=c.string();
    if(c.position>hashOffset)throw std::runtime_error("FMD header identities too long");
    std::array<char,64> hash{};file.read(hashOffset,hash.data(),64);l.identity.artifact_sha256.assign(hash.data(),64);
    for(char x:hash)if(!((x>='0' && x<='9')||(x>='a' && x<='f')))throw std::runtime_error("invalid FMD checksum field");
    const auto directoryEnd=checkedAdd(headerBytes,l.words*8);
    l.blocks=checkedAdd(directoryEnd,63)&~63ULL;
    if(l.count/64+1>std::uint64_t(std::numeric_limits<off_t>::max())/64)throw std::runtime_error("FMD rank size overflow");
    l.total=checkedAdd(l.blocks,(l.count/64+1)*64);
    if(l.total!=std::uint64_t(file.initial.st_size))throw std::runtime_error("FMD file size mismatch");
    return l;
}
void identityCheck(const FmdLayout& l,const ISearchIndex& core,const IReferenceData& reference) {
    const auto& sa=static_cast<const SuffixArrayIndex&>(core);
    if(l.identity.core_index_sha256!=core.identity().artifact_sha256 ||
       l.identity.reference_semantic_id!=reference.view().semantic_id ||
       l.count!=sa.suffixArray().size() || l.physical!=sa.physicalLength())throw std::runtime_error("FMD core/reference/count/physical identity mismatch");
}
std::string digest(const File& file) {
    Sha256 hash;std::vector<std::byte> buffer(1<<20);
    file.read(0,buffer.data(),hashOffset);hash.update(std::span(buffer.data(),hashOffset));
    const std::array<std::byte,64> zero{};hash.update(zero);
    for(auto at=headerBytes;at<std::uint64_t(file.initial.st_size);){
        const auto n=std::min<std::uint64_t>(buffer.size(),file.initial.st_size-at);
        file.read(at,buffer.data(),n);hash.update(std::span(buffer.data(),n));at+=n;}
    return hash.finish();
}
FmdBiInterval extended(const KrinonFmdExtension& ext,FmdBiInterval bi,unsigned base,const FmdRankPair& ranks) {
    const auto a=base^3;std::uint64_t offset=0;
    for(unsigned b=a+1;b<4;++b)offset+=ranks.upper[b]-ranks.lower[b];
    return {bi.forward+offset,ext.c(a)+ranks.lower[a],ranks.upper[a]-ranks.lower[a]};
}
}
namespace detail {
bool fmdHasPopcnt() noexcept {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    return __builtin_cpu_supports("popcnt");
#else
    return false;
#endif
}
}
FmdBiInterval KrinonFmdExtension::extendPortable(FmdBiInterval bi,unsigned base) const noexcept {
    return extended(*this,bi,base,detail::fmdRankPortable(blocks_,bi.reverse,bi.reverse+bi.count));
}
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("popcnt")))
#endif
FmdBiInterval KrinonFmdExtension::extendPopcnt(FmdBiInterval bi,unsigned base) const noexcept {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    return extended(*this,bi,base,detail::fmdRankPopcnt(blocks_,bi.reverse,bi.reverse+bi.count));
#else
    return extendPortable(bi,base);
#endif
}
Result<IndexExtensionLease> KrinonFmdExtensionBackend::build(const IndexExtensionRequest&,SearchIndexLease,ReferenceLease){return failure("FMD requires bounded offline conversion");}
Status KrinonFmdExtensionBackend::save(const IIndexExtension&,const std::filesystem::path&){return failure("FMD is published by bounded offline conversion");}
Result<IndexExtensionLease> KrinonFmdExtensionBackend::load(const IndexExtensionRequest& request,SearchIndexLease core,ReferenceLease reference) {
    try {
        File file(request.artifact);const auto l=parseFmd(file);identityCheck(l,*core,*reference);
        if(digest(file)!=l.identity.artifact_sha256)throw std::runtime_error("FMD checksum mismatch");
        auto mapping=MappedIndexFile::open(request.artifact,l.total);if(!mapping)throw std::runtime_error("cannot map FMD");
        file.unchanged();struct stat path{};
        if(::stat(request.artifact.c_str(),&path) || path.st_dev!=file.initial.st_dev || path.st_ino!=file.initial.st_ino)throw std::runtime_error("FMD path changed");
        auto out=std::make_shared<KrinonFmdExtension>();out->identity_=l.identity;
        out->identity_.backend_id=krinon_fmd_extension_id;out->identity_.format_id="krinon-filtered-fmd-extension";out->identity_.format_version=1;
        out->config_={l.k,0};out->owner_=mapping;out->count_=l.count;out->cumulative_=l.cumulative;
        out->directory_=KrinonKmerDirectory::fromWords(l.rank_bits,l.count_bits,PackedSuffixArray::fromView(64,l.words,
            std::span(mapping->data+headerBytes,mapping->size-headerBytes),mapping));
        out->blocks_=reinterpret_cast<const FmdBlock*>(mapping->data+l.blocks);
        std::uint64_t previous=0;
        for(std::uint64_t code=0;code<(1ULL<<(2*l.k));++code){const auto e=out->entry(code);
            if(e.prefix>l.k || e.begin>l.count || e.count>l.count-e.begin || (e.count && (e.prefix!=l.k || e.begin<previous)))throw std::runtime_error("invalid FMD directory interval");
            if(e.count)previous=e.begin+e.count;}
        mapping->ready(mapping->size);return IndexExtensionLease(out);
    }catch(const std::exception& e){return failure(e.what());}
}
Status KrinonFmdExtensionBackend::convert(const std::filesystem::path& legacy,const std::filesystem::path& output,
    SearchIndexLease core,ReferenceLease reference,unsigned threads,std::function<void()> verify_inputs) {
    try {
        if constexpr(std::endian::native!=std::endian::little)throw std::runtime_error("FMD requires little endian host");
        if(threads<1 || threads>256)throw std::runtime_error("FMD threads must be 1..256");
        if(std::filesystem::exists(output))throw std::runtime_error("FMD destination exists; refusing overwrite");
        if(verify_inputs)verify_inputs();
        File input(legacy);const auto old=parseLegacy(input);
        const auto& index=static_cast<const SuffixArrayIndex&>(*core);const auto& sa=index.suffixArray();
        if(old.identity.core_index_sha256!=core->identity().artifact_sha256 || old.identity.reference_semantic_id!=reference->view().semantic_id || old.count!=sa.size())throw std::runtime_error("legacy source identity mismatch");
        const auto genome=makeStarPhysicalSequence(static_cast<const GenomeReferenceData&>(*reference),0);
        if(genome.size()!=index.physicalLength())throw std::runtime_error("FMD physical length mismatch");
        // C comes from first characters in the original SA, never BWT totals.
        std::array<std::uint64_t,5> cumulative{};
        for(unsigned a=1;a<4;++a){std::uint64_t lo=0,hi=sa.size();while(lo<hi){const auto m=lo+(hi-lo)/2;
            if(sa[m]>=genome.size())throw std::runtime_error("invalid FMD SA position");
            if(genome[sa[m]]<a)lo=m+1;else hi=m;}cumulative[a]=lo;}cumulative[4]=sa.size();
        std::ostringstream header(std::ios::binary);header.write("KRFMD001",8);binary::put32(header,1);binary::put32(header,old.k);
        binary::put32(header,64);binary::put32(header,1);binary::put64(header,sa.size());binary::put64(header,genome.size());
        for(auto c:cumulative)binary::put64(header,c);
        binary::put32(header,old.rank_bits);binary::put32(header,old.count_bits);binary::put64(header,old.words);
        binary::putString(header,old.identity.core_index_sha256);binary::putString(header,old.identity.reference_semantic_id);
        Sha256 options;options.update("filtered-fmd-v1:ACGT<Npad:nonempty:STAR-ranks:64block:"+std::to_string(old.k)+":"+old.identity.artifact_sha256);
        binary::putString(header,options.finish());
        auto bytes=header.str();if(bytes.size()>hashOffset)throw std::runtime_error("FMD identities exceed header");bytes.resize(headerBytes,0);
        const auto blockOffset=(headerBytes+old.words*8+63)&~63ULL;
        const auto blockCount=sa.size()/64+1,total=checkedAdd(blockOffset,blockCount*64);
        auto temporary=output;temporary+=".writing";File result(temporary,O_RDWR|O_CREAT|O_EXCL);
        if(::ftruncate(result.fd,total))throw std::runtime_error("cannot size FMD output");
        result.write(0,bytes.data(),bytes.size());copy(input,old.directory,result,headerBytes,old.words*8);
        // Continuous rank ranges: bounded worker buffers, no full BWT or unpacked SA.
        threads=std::min<std::uint64_t>(threads,blockCount);
        std::vector<std::array<std::uint64_t,4>> totals(threads),offsets(threads);
        std::vector<std::jthread> workers;std::mutex mutex;std::exception_ptr error;
        for(unsigned worker=0;worker<threads;++worker)workers.emplace_back([&,worker]{try{
            std::array<FmdBlock,4096> buffer{};auto counts=std::array<std::uint64_t,4>{};
            const auto begin=blockCount*worker/threads,end=blockCount*(worker+1)/threads;
            for(auto block=begin;block<end;){const auto batch=std::min<std::uint64_t>(buffer.size(),end-block);
                for(std::uint64_t j=0;j<batch;++j){auto& value=buffer[j];value={};std::copy(counts.begin(),counts.end(),value.checkpoint);
                    const auto rank=(block+j)*64;
                    for(unsigned i=0;i<64 && rank+i<sa.size();++i){const auto pos=sa[rank+i];
                        if(pos>=genome.size() || genome[pos]>=4)throw std::runtime_error("invalid filtered FMD suffix");
                        if(pos && genome[pos-1]<4){const auto a=genome[pos-1];value.plane[a]|=1ULL<<i;++counts[a];}}
                }result.write(blockOffset+block*64,buffer.data(),batch*64);block+=batch;}
            totals[worker]=counts;
        }catch(...){std::lock_guard lock(mutex);if(!error)error=std::current_exception();}});
        for(auto& worker:workers)worker.join();if(error)std::rethrow_exception(error);
        for(unsigned w=1;w<threads;++w)for(unsigned a=0;a<4;++a)offsets[w][a]=offsets[w-1][a]+totals[w-1][a];
        if(::fstat(result.fd,&result.initial))throw std::runtime_error("cannot inspect FMD output");
        std::array<FmdBlock,4096> buffer{};
        for(unsigned w=0;w<threads;++w){const auto end=blockCount*(w+1)/threads;
            for(auto block=blockCount*w/threads;block<end;){const auto batch=std::min<std::uint64_t>(buffer.size(),end-block);
                result.read(blockOffset+block*64,buffer.data(),batch*64);
                for(std::uint64_t j=0;j<batch;++j)for(unsigned a=0;a<4;++a)buffer[j].checkpoint[a]+=offsets[w][a];
                result.write(blockOffset+block*64,buffer.data(),batch*64);block+=batch;}}
        // Full bounded structural validation before publication. Validate every
        // checkpoint and bitmap, including unused tail bits, then every directory
        // entry. These checks never retain a second output-sized allocation.
        std::array<std::uint64_t,4> verified{};
        for(std::uint64_t block=0;block<blockCount;){const auto batch=std::min<std::uint64_t>(buffer.size(),blockCount-block);
            result.read(blockOffset+block*64,buffer.data(),batch*64);
            for(std::uint64_t j=0;j<batch;++j){const auto& v=buffer[j];std::uint64_t occupied=0;
                const auto start=(block+j)*64,remaining=std::min<std::uint64_t>(64,sa.size()-std::min(start,std::uint64_t(sa.size())));
                const auto mask=remaining==64 ? ~0ULL : detail::fmdMask(remaining);
                for(unsigned a=0;a<4;++a){if(v.checkpoint[a]!=verified[a] || (occupied&v.plane[a]) || (v.plane[a]&~mask))throw std::runtime_error("FMD block verification failed");
                    occupied|=v.plane[a];verified[a]+=detail::fmdPortablePopcount(v.plane[a]);}}
            block+=batch;}
        const auto stride=(4+old.rank_bits+old.count_bits+63)/64;
        std::uint64_t previous=0;
        for(std::uint64_t code=0;code<(1ULL<<(2*old.k));){const auto entries=std::min<std::uint64_t>(32768,(1ULL<<(2*old.k))-code);
            std::vector<std::uint8_t> data(entries*stride*8);result.read(headerBytes+code*stride*8,data.data(),data.size());
            const auto directory=KrinonKmerDirectory::fromWords(old.rank_bits,old.count_bits,PackedSuffixArray::fromBytes(64,entries*stride,std::move(data)));
            for(std::uint64_t i=0;i<entries;++i){const auto e=directory[i];
                if(e.prefix>old.k || e.begin>sa.size() || e.count>sa.size()-e.begin || (e.count && (e.prefix!=old.k || e.begin<previous)))throw std::runtime_error("FMD directory verification failed");
                if(e.count)previous=e.begin+e.count;}code+=entries;}
        input.unchanged();const auto hash=digest(result);result.write(hashOffset,hash.data(),hash.size());
        if(::fsync(result.fd))throw std::runtime_error("cannot sync FMD output");
        const auto layout=parseFmd(result);identityCheck(layout,*core,*reference);
        if(digest(result)!=hash)throw std::runtime_error("FMD final checksum verification failed");
        input.unchanged();if(verify_inputs)verify_inputs();
        if(::syscall(SYS_renameat2,AT_FDCWD,temporary.c_str(),AT_FDCWD,output.c_str(),1))throw std::runtime_error("cannot publish FMD without replacement");
        return std::monostate{};
    }catch(const std::exception& e){return failure(e.what());}
}
} // namespace krinon::star2711b
