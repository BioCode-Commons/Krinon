#include "krinon_tail_extension.hpp"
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
    int fd = -1; struct stat initial{};
    explicit File(const std::filesystem::path& path, int flags = O_RDONLY) {
        fd = ::open(path.c_str(), flags | O_CLOEXEC, 0600);
        if (fd < 0 || ::fstat(fd, &initial) || initial.st_size < 0) {
            if (fd >= 0) ::close(fd);
            throw std::runtime_error("cannot open tail extension file: " + path.string());
        }
    }
    ~File() { if(fd >= 0) ::close(fd); }
    void unchanged() const {
        struct stat now{};
        if (::fstat(fd,&now) || initial.st_dev!=now.st_dev || initial.st_ino!=now.st_ino ||
            initial.st_size!=now.st_size || initial.st_mtim.tv_sec!=now.st_mtim.tv_sec ||
            initial.st_mtim.tv_nsec!=now.st_mtim.tv_nsec || initial.st_ctim.tv_sec!=now.st_ctim.tv_sec ||
            initial.st_ctim.tv_nsec!=now.st_ctim.tv_nsec)
            throw std::runtime_error("tail extension input changed during read");
    }
    void read(std::uint64_t at, void* data, std::size_t bytes) const {
        if(at>std::uint64_t(initial.st_size) || bytes>std::uint64_t(initial.st_size)-at)
            throw std::runtime_error("truncated tail extension section");
        auto* p=static_cast<char*>(data);
        while(bytes) {
            const auto n=::pread(fd,p,bytes,static_cast<off_t>(at));
            if(n<0 && errno==EINTR) continue;
            if(n<=0) throw std::runtime_error("cannot read tail extension");
            p+=n;at+=n;bytes-=n;
        }
    }
    void write(std::uint64_t at, const void* data, std::size_t bytes) const {
        auto* p=static_cast<const char*>(data);
        while(bytes) {
            const auto n=::pwrite(fd,p,bytes,static_cast<off_t>(at));
            if(n<0 && errno==EINTR) continue;
            if(n<=0) throw std::runtime_error("cannot write tail extension");
            p+=n;at+=n;bytes-=n;
        }
    }
};
std::uint64_t checkedAdd(std::uint64_t a,std::uint64_t b) {
    if(b>std::uint64_t(std::numeric_limits<off_t>::max())-a) throw std::runtime_error("tail extension offset overflow");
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
        const auto n=number(4);if(n>limit)throw std::runtime_error("oversized tail extension identity");
        std::string result(n,'\0');file.read(position,result.data(),n);position+=n;return result;
    }
    void skip(std::uint64_t bytes) {
        if(position>std::uint64_t(file.initial.st_size) || bytes>std::uint64_t(file.initial.st_size)-position)
            throw std::runtime_error("truncated tail extension section");
        position+=bytes;
    }
};
struct Layout {
    unsigned k=0,rank_bits=0,count_bits=0;
    IndexExtensionIdentity identity;
    std::uint64_t directory=0,words=0,lcp=0,count=0,keys=0,payload=0;
};
Layout parse(const File& file,bool legacy) {
    Cursor c{file};char magic[8];file.read(0,magic,8);c.position=8;
    Layout l;
    if(std::string_view(magic,8)!=(legacy?"KRSEARCH":"KRTAIL08") || c.number(4)!=(legacy?3:1))
        throw std::runtime_error("tail8 requires legacy v3 or tail8 v1 format");
    l.k=c.number(4);
    if(l.k<1 || l.k>15 || c.number(4)!=(legacy?16:8))
        throw std::runtime_error("tail8 requires k 1..15 and legacy 16 samples / tail width 8");
    if(!legacy && c.number(4)!=1) throw std::runtime_error("unknown tail8 encoding (expected saturated-T little-endian)");
    for(auto* s:{&l.identity.artifact_sha256,&l.identity.core_index_sha256,
                 &l.identity.reference_semantic_id,&l.identity.build_options_sha256}) *s=c.string();
    l.payload=c.position;l.rank_bits=c.number(4);l.count_bits=c.number(4);
    if(l.rank_bits<1 || l.rank_bits>64 || l.count_bits<1 || l.count_bits>64 || c.number(4)!=64)
        throw std::runtime_error("invalid tail8 directory widths");
    l.words=c.number(8);
    const auto expected=(1ULL<<(2*l.k))*((4+l.rank_bits+l.count_bits+63)/64);
    if(l.words!=expected)throw std::runtime_error("invalid tail8 directory size");
    l.directory=c.position;c.skip(l.words*8);
    if(legacy) {
        if(c.number(4)!=32 || c.number(8)!=(1ULL<<(2*l.k))*16)
            throw std::runtime_error("invalid legacy dense samples");
        c.skip((1ULL<<(2*l.k))*64);
    }
    const auto lcp_bytes=c.number(8);
    if(!lcp_bytes)throw std::runtime_error("empty tail8 LCP");
    l.count=lcp_bytes-1;l.lcp=c.position;c.skip(lcp_bytes);
    if(!legacy) {
        if(c.number(8)!=l.count || l.count>std::uint64_t(std::numeric_limits<off_t>::max())/2)
            throw std::runtime_error("invalid tail8 rank count");
        l.keys=c.position;c.skip(l.count*2);
    }
    if(c.position!=std::uint64_t(file.initial.st_size))throw std::runtime_error("tail8 file size mismatch");
    return l;
}
void identityCheck(const Layout& l, const ISearchIndex& core,const IReferenceData& reference) {
    if(l.identity.core_index_sha256!=core.identity().artifact_sha256 ||
       l.identity.reference_semantic_id!=reference.view().semantic_id ||
       l.count!=static_cast<const SuffixArrayIndex&>(core).suffixArray().size())
        throw std::runtime_error("tail8 reference/core identity or suffix count mismatch");
}
void copy(const File& in,std::uint64_t at,const File& out,std::uint64_t destination,std::uint64_t bytes) {
    std::vector<char> buffer(1<<20);
    while(bytes) {const auto n=std::min<std::uint64_t>(bytes,buffer.size());in.read(at,buffer.data(),n);
        out.write(destination,buffer.data(),n);at+=n;destination+=n;bytes-=n;}
}
}
Result<IndexExtensionLease> KrinonTailExtensionBackend::load(const IndexExtensionRequest& request,
    SearchIndexLease core,ReferenceLease reference) {
    try {
        File input(request.artifact);const auto l=parse(input,false);identityCheck(l,*core,*reference);
        auto mapping=MappedIndexFile::open(request.artifact,input.initial.st_size);
        if(!mapping)throw std::runtime_error("cannot map tail8 extension");
        input.unchanged();
        // The path must still designate the descriptor parsed above.
        struct stat path_stat{};
        if(::stat(request.artifact.c_str(),&path_stat) || path_stat.st_dev!=input.initial.st_dev ||
           path_stat.st_ino!=input.initial.st_ino)throw std::runtime_error("tail8 path identity changed");
        auto out=std::make_shared<KrinonTailExtension>();
        out->identity_=l.identity;out->identity_.backend_id=krinon_tail_extension_id;
        out->identity_.format_id="krinon-tail8-extension";out->identity_.format_version=1;
        out->config_={l.k,16};out->owner_=mapping;
        out->directory_=KrinonKmerDirectory::fromWords(l.rank_bits,l.count_bits,
            PackedSuffixArray::fromView(64,l.words,std::span(mapping->data+l.directory,mapping->size-l.directory),mapping));
        out->lcp_={mapping->data+l.lcp,l.count+1};out->keys_=mapping->data+l.keys;
        std::uint64_t previous_end=0;
        for(std::uint64_t code=0;code<(1ULL<<(2*l.k));++code) {
            const auto e=out->entry(code);
            if(e.prefix>l.k || e.begin>l.count || e.count>l.count-e.begin ||
               (e.count && (e.prefix!=l.k || e.begin<previous_end)))
                throw std::runtime_error("invalid tail8 canonical bucket bounds");
            if(e.count)previous_end=e.begin+e.count;
        }
        mapping->ready(mapping->size);
        return IndexExtensionLease(out);
    } catch(const std::exception& e) { return failure(e.what()); }
}
Result<IndexExtensionLease> KrinonTailExtensionBackend::build(const IndexExtensionRequest&,SearchIndexLease,ReferenceLease) {
    return failure("tail8 uses bounded offline conversion: krinon-build-tail-extension");
}
Status KrinonTailExtensionBackend::save(const IIndexExtension&,const std::filesystem::path&) {
    return failure("tail8 is published by offline conversion; refusing an extra full-table copy");
}
Status KrinonTailExtensionBackend::convert(const std::filesystem::path& legacy,const std::filesystem::path& output,
    SearchIndexLease core,ReferenceLease reference,unsigned threads) {
    try {
        if(threads<1 || threads>256)throw std::runtime_error("tail8 builder threads must be 1..256");
        if(std::filesystem::exists(output))throw std::runtime_error("tail8 destination exists; refusing overwrite");
        File input(legacy);const auto l=parse(input,true);identityCheck(l,*core,*reference);
        std::vector<std::uint8_t> words(l.words*8);
        input.read(l.directory,words.data(),words.size());
        const auto directory=KrinonKmerDirectory::fromWords(l.rank_bits,l.count_bits,
            PackedSuffixArray::fromBytes(64,l.words,std::move(words)));
        const auto& index=static_cast<const SuffixArrayIndex&>(*core);
        const auto genome=makeStarPhysicalSequence(static_cast<const GenomeReferenceData&>(*reference),0);
        if(genome.size()!=index.physicalLength())throw std::runtime_error("tail8 physical genome length mismatch");
        const auto buckets=1ULL<<(2*l.k);
        std::uint64_t previous_end=0;
        for(std::uint64_t code=0;code<buckets;++code) {
            const auto e=directory[code];
            if(e.prefix>l.k || e.begin>l.count || e.count>l.count-e.begin ||
               (e.count && (e.prefix!=l.k || e.begin<previous_end)))
                throw std::runtime_error("invalid legacy canonical bucket bounds");
            if(e.count)previous_end=e.begin+e.count;
        }
        std::ostringstream header(std::ios::binary);header.write("KRTAIL08",8);
        binary::put32(header,1);binary::put32(header,l.k);binary::put32(header,8);binary::put32(header,1);
        const auto hash_offset=std::uint64_t(header.tellp())+4;
        binary::putString(header,std::string(64,'0'));
        binary::putString(header,l.identity.core_index_sha256);binary::putString(header,l.identity.reference_semantic_id);
        Sha256 options;options.update("tail8-v1:saturated-T:little-endian:"+std::to_string(l.k)+":"+l.identity.artifact_sha256);
        binary::putString(header,options.finish());
        const auto payload=std::uint64_t(header.tellp());
        binary::put32(header,l.rank_bits);binary::put32(header,l.count_bits);binary::put32(header,64);binary::put64(header,l.words);
        const auto directory_at=std::uint64_t(header.tellp());
        const auto lcp_size_at=checkedAdd(directory_at,l.words*8);
        const auto lcp_at=checkedAdd(lcp_size_at,8);
        const auto count_at=checkedAdd(lcp_at,l.count+1);
        const auto keys_at=checkedAdd(count_at,8);
        if(l.count>std::uint64_t(std::numeric_limits<off_t>::max())/2)throw std::runtime_error("tail8 key size overflow");
        const auto total=checkedAdd(keys_at,l.count*2);
        const auto temporary=std::filesystem::path(output.string()+".writing");
        File result(temporary,O_RDWR|O_CREAT|O_EXCL);
        // Sparse zero initialization explicitly gives every unused SA rank key 0.
        if(::ftruncate(result.fd,total))throw std::runtime_error("cannot size tail8 output");
        const auto h=header.str();result.write(0,h.data(),h.size());
        copy(input,l.directory,result,directory_at,l.words*8);
        std::ostringstream sizes;binary::put64(sizes,l.count+1);const auto a=sizes.str();result.write(lcp_size_at,a.data(),8);
        copy(input,l.lcp,result,lcp_at,l.count+1);
        sizes.str({});sizes.clear();binary::put64(sizes,l.count);const auto b=sizes.str();result.write(count_at,b.data(),8);
        std::atomic<bool> failed=false;std::exception_ptr error;std::mutex mutex;
        std::vector<std::jthread> workers;
        for(unsigned worker=0;worker<threads;++worker)workers.emplace_back([&,worker] {
            try {
                std::vector<std::uint8_t> buffer(1<<18);
                std::uint64_t block_begin=0;std::size_t used=0;
                const auto flush=[&] {
                    if(used)result.write(keys_at+block_begin*2,buffer.data(),used);
                    used=0;
                };
                for(std::uint64_t code=buckets*worker/threads;code<buckets*(worker+1)/threads && !failed;++code) {
                    const auto e=directory[code];std::uint32_t previous_key=0;
                    for(auto rank=e.begin;rank<e.begin+e.count;++rank) {
                        const auto physical=index.suffixArray()[rank];
                        if(physical>genome.size() || l.k>genome.size()-physical)
                            throw std::runtime_error("tail8 suffix physical bounds invalid");
                        const auto start=physical+l.k;
                        const auto key=detail::saturatedTail(genome.data()+start,genome.size()-start,8);
                        if(rank!=e.begin && key<previous_key)throw std::runtime_error("tail8 keys not monotone");
                        previous_key=key;
                        // Adjacent canonical buckets share an output block.
                        // Holes remain explicitly zero from ftruncate.
                        if(used && (rank!=block_begin+used/2 || used==buffer.size()))flush();
                        if(!used)block_begin=rank;
                        buffer[used++]=key&255;buffer[used++]=key>>8;
                    }
                }
                flush();
            }catch(...) {failed=true;std::lock_guard lock(mutex);if(!error)error=std::current_exception();}
        });
        for(auto& t:workers)t.join();if(error)std::rethrow_exception(error);
        input.unchanged();
        // Stream verification/hash after generation, without mapping the output.
        struct stat completed{};if(::fstat(result.fd,&completed) || std::uint64_t(completed.st_size)!=total)
            throw std::runtime_error("tail8 completed size mismatch");
        result.initial=completed;Sha256 hash;std::vector<std::byte> buffer(1<<20);
        for(auto at=payload;at<total;) {const auto n=std::min<std::uint64_t>(buffer.size(),total-at);
            result.read(at,buffer.data(),n);hash.update(std::span(buffer.data(),n));at+=n;}
        const auto digest=hash.finish();result.write(hash_offset,digest.data(),digest.size());
        if(::fsync(result.fd))throw std::runtime_error("cannot sync tail8 output");
        const auto validation=parse(result,false);identityCheck(validation,*core,*reference);
        // Linux atomic publication refuses an existing target even on a race.
        if(::syscall(SYS_renameat2,AT_FDCWD,temporary.c_str(),AT_FDCWD,output.c_str(),1)!=0)
            throw std::runtime_error("cannot publish tail8 without replacement");
        return std::monostate{};
    }catch(const std::exception& e) { return failure(e.what()); }
}
} // namespace krinon::star2711b
