#include "krinon_fmd_jump_keys.hpp"
#include "../common/sha256.hpp"
#include "../common/owned_page_range.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/mman.h>
#include <unistd.h>
namespace krinon::star2711b {
namespace {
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

};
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
Layout parse(const File& file) {
    Cursor c{file};char magic[8];file.read(0,magic,8);c.position=8;
    Layout l;
    if(std::string_view(magic,8)!="KRTAIL08" || c.number(4)!=1)
        throw std::runtime_error("jump keys require tail8 v1 format");
    l.k=c.number(4);
    if(l.k<1 || l.k>15 || c.number(4)!=8)
        throw std::runtime_error("jump keys require k 1..15 and tail width 8");
    if(c.number(4)!=1) throw std::runtime_error("unknown tail8 encoding (expected saturated-T little-endian)");
    for(auto* s:{&l.identity.artifact_sha256,&l.identity.core_index_sha256,
                 &l.identity.reference_semantic_id,&l.identity.build_options_sha256}) *s=c.string();
    l.payload=c.position;l.rank_bits=c.number(4);l.count_bits=c.number(4);
    if(l.rank_bits<1 || l.rank_bits>64 || l.count_bits<1 || l.count_bits>64 || c.number(4)!=64)
        throw std::runtime_error("invalid tail8 directory widths");
    l.words=c.number(8);
    const auto expected=(1ULL<<(2*l.k))*((4+l.rank_bits+l.count_bits+63)/64);
    if(l.words!=expected)throw std::runtime_error("invalid tail8 directory size");
    l.directory=c.position;c.skip(l.words*8);
    const auto lcp_bytes=c.number(8);
    if(!lcp_bytes)throw std::runtime_error("empty tail8 LCP");
    l.count=lcp_bytes-1;l.lcp=c.position;c.skip(lcp_bytes);
    {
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
}
Result<std::shared_ptr<const KrinonFmdJumpKeys>> KrinonFmdJumpKeys::load(
    const std::filesystem::path& path,SearchIndexLease core,ReferenceLease reference,
    unsigned expected_k,std::function<void()> before_publish) {
    try {
        using Clock=std::chrono::steady_clock;
        const auto started=Clock::now();
        File file(path);const auto layout=parse(file);identityCheck(layout,*core,*reference);
        if(layout.k!=expected_k)throw std::runtime_error("jump keys k differs from FMD directory");
        if(layout.identity.artifact_sha256.size()!=64)throw std::runtime_error("jump keys invalid checksum identity");
        if(layout.count>std::numeric_limits<std::size_t>::max()/2)throw std::runtime_error("jump keys allocation overflow");
        auto out=std::make_shared<KrinonFmdJumpKeys>();out->count_=layout.count;out->k_=layout.k;
        out->keys_=std::make_unique_for_overwrite<std::uint8_t[]>(layout.count*2);
        const auto* setting=std::getenv("KRINON_INDEX_ANON_HUGE");
        const auto begin=reinterpret_cast<std::uintptr_t>(out->keys_.get());
        if(setting && std::string_view(setting)=="1") {
            const auto page=::sysconf(_SC_PAGESIZE);std::pair<std::size_t,std::size_t> advice{};
            if(page>0)advice=detail::genomeAdviceRange(begin,layout.count*2,page);
            const auto rc=advice.second ? ::madvise(out->keys_.get()+advice.first,advice.second,MADV_HUGEPAGE) : -1;
            std::fprintf(stderr,"fmd_jump_keys_advice phase=before_init pid=%ld buffer_begin=%llu buffer_bytes=%llu advice_begin=%llu advice_bytes=%zu outcome=%s errno=%d\n",
                long(::getpid()),(unsigned long long)begin,(unsigned long long)(layout.count*2),
                (unsigned long long)(begin+advice.first),advice.second,rc==0?"advised":"fallback",rc==0?0:errno);
        }
        Sha256 hash;std::vector<std::byte> buffer(1<<20);
        // A single sequential payload pass: discarded sections use bounded scratch;
        // keys are read straight into their sole final allocation and hashed there.
        for(auto at=layout.payload;at<layout.keys;) {
            const auto n=std::min<std::uint64_t>(buffer.size(),layout.keys-at);
            file.read(at,buffer.data(),n);hash.update(std::span(buffer.data(),n));at+=n;
        }
        const auto keys_start=Clock::now();
        for(std::uint64_t offset=0;offset<layout.count*2;) {
            const auto n=std::min<std::uint64_t>(1<<20,layout.count*2-offset);
            auto* destination=out->keys_.get()+offset;file.read(layout.keys+offset,destination,n);
            hash.update(std::as_bytes(std::span(destination,n)));offset+=n;
        }
        const auto keys_end=Clock::now();
        if(hash.finish()!=layout.identity.artifact_sha256)throw std::runtime_error("jump keys tail8 payload checksum mismatch");
        if(before_publish)before_publish();
        file.unchanged();struct stat current{};
        if(::stat(path.c_str(),&current) || current.st_dev!=file.initial.st_dev || current.st_ino!=file.initial.st_ino)
            throw std::runtime_error("jump keys path identity changed during load");
        out->identity_=layout.identity;out->identity_.backend_id=krinon_fmd_jump_keys_id;
        out->identity_.format_id="krinon-tail8-keys-only";out->identity_.format_version=1;
        const auto elapsed=[](auto a,auto b){return std::chrono::duration<double>(b-a).count();};
        std::fprintf(stderr,"fmd_jump_keys_load payload_bytes=%llu keys_bytes=%llu discarded_sections_seconds=%.9f keys_read_checksum_seconds=%.9f total_seconds=%.9f directory_owned=0 LCP_loaded=0 mapped_bytes=0\n",
            (unsigned long long)(file.initial.st_size-layout.payload),(unsigned long long)(layout.count*2),
            elapsed(started,keys_start),elapsed(keys_start,keys_end),elapsed(started,Clock::now()));
        return std::shared_ptr<const KrinonFmdJumpKeys>(std::move(out));
    }catch(const std::exception& e){return Failure{ErrorKind::Index,Stage::Reference,{},1,e.what()};}
}
}
