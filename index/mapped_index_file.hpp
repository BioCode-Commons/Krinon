#pragma once

#include <algorithm>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>

#if defined(__unix__)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace krinon::star2711b {

// Copy/identity failures must not be mistaken for an unavailable mapping and
// retried through the callers' ordinary stream-loading fallback.
class IndexMappingError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Immutable index tables retain mappings through shared leases. The opt-in
// anonymous copy trades file-page sharing for potential transparent huge pages.
struct MappedIndexFile {
    const std::uint8_t* data=nullptr;
    std::size_t size=0;
    bool anonymous=false;
    MappedIndexFile() = default;
    MappedIndexFile(const MappedIndexFile&) = delete;
    MappedIndexFile& operator=(const MappedIndexFile&) = delete;
    ~MappedIndexFile() {
#if defined(__unix__)
        if (data) ::munmap(const_cast<std::uint8_t*>(data),size);
#endif
    }
    static std::shared_ptr<MappedIndexFile> open(const std::filesystem::path& path,
        std::uint64_t expected_size, std::uint64_t mapped_size = 0) {
#if defined(__unix__)
        const auto* option=std::getenv("KRINON_INDEX_ANON_HUGE");
        const bool requested=option && std::string_view(option)=="1";
        if (!mapped_size) mapped_size=expected_size;
        auto result=std::make_shared<MappedIndexFile>();
        std::uint64_t copied=0;
        const auto fatal=[&](const char* reason, int error=0) -> void {
            if (requested) record(path,"none","fatal",reason,error,mapped_size,copied,nullptr);
            throw IndexMappingError("index mapping "+std::string(reason)+" errno="+
                                    std::to_string(error)+": "+path.string());
        };
        struct Descriptor { int value; ~Descriptor() { if(value>=0) ::close(value); } } fd{
            ::open(path.c_str(),O_RDONLY|O_CLOEXEC)};
        if (fd.value<0) { if(requested) fatal("open",errno); return {}; }
        struct stat before{};
        if (::fstat(fd.value,&before)!=0) { if(requested) fatal("fstat_before",errno); return {}; }
        if (before.st_size<0 || std::uint64_t(before.st_size)!=expected_size) {
            if(requested) fatal("size_changed"); return {};
        }
        // Only the seven readable packed-word guard bytes may extend past EOF.
        // Prefix mappings must copy real following metadata, not zero that guard.
        if (!mapped_size || mapped_size>std::numeric_limits<std::size_t>::max() ||
            expected_size>std::uint64_t(std::numeric_limits<off_t>::max()) ||
            (mapped_size>expected_size && mapped_size-expected_size>7)) {
            if(requested) fatal("invalid_range"); return {};
        }
        const char* fallback="none";
        int fallback_error=0;
        if (requested) {
#if defined(MADV_HUGEPAGE) && defined(MAP_ANONYMOUS)
            void* address=::mmap(nullptr,mapped_size,PROT_READ|PROT_WRITE,
                                 MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
            if (address==MAP_FAILED) { fallback="anonymous_mmap"; fallback_error=errno; }
            else {
                // The lease owns cleanup even if reading or identity checks throw.
                result->data=static_cast<const std::uint8_t*>(address);
                result->size=static_cast<std::size_t>(mapped_size);
                result->anonymous=true;
                if (::madvise(address,mapped_size,MADV_HUGEPAGE)!=0) {
                    fallback="huge_advice"; fallback_error=errno;
                } else {
                    const auto copy_bytes=std::min(mapped_size,expected_size);
                    while (copied<copy_bytes) {
                        const auto chunk=static_cast<std::size_t>(std::min<std::uint64_t>(copy_bytes-copied,64ULL<<20));
                        const auto count=::pread(fd.value,static_cast<std::uint8_t*>(address)+copied,
                                                 chunk,static_cast<off_t>(copied));
                        if (count<0 && errno==EINTR) continue;
                        if (count<0) fatal("pread",errno);
                        if (count==0) fatal("premature_eof");
                        copied+=static_cast<std::uint64_t>(count);
                    }
                    struct stat after{};
                    if (::fstat(fd.value,&after)!=0) fatal("fstat_after",errno);
                    if (!sameIdentity(before,after)) fatal("identity_changed");
                    if (::mprotect(address,mapped_size,PROT_READ)==0) {
                        record(path,"anonymous","ready","none",0,mapped_size,copied,result.get());
                        return result;
                    }
                    fallback="read_only_protection"; fallback_error=errno;
                }
                // Recoverable attempt failure: release before mapping the file.
                result.reset();
                result=std::make_shared<MappedIndexFile>();
            }
#else
            fallback="huge_advice_unavailable";
#endif
            struct stat after{};
            if (::fstat(fd.value,&after)!=0) fatal("fstat_fallback",errno);
            if (!sameIdentity(before,after)) fatal("identity_changed");
        }
        // File mmap cannot supply a guard in a whole page beyond EOF. Let the
        // existing owned-buffer loader supply that rare guard safely instead.
        const auto page=::sysconf(_SC_PAGESIZE);
        if (mapped_size>expected_size && (page<=0 ||
            (mapped_size-1)/std::uint64_t(page)>=(expected_size+std::uint64_t(page)-1)/std::uint64_t(page))) {
            if(requested) record(path,"stream_fallback","fallback","file_guard_page",0,mapped_size,copied,nullptr);
            return {};
        }
        int flags=MAP_PRIVATE;
#if defined(MAP_POPULATE)
        flags |= MAP_POPULATE;
#endif
        void* address=::mmap(nullptr,mapped_size,PROT_READ,flags,fd.value,0);
        if (address==MAP_FAILED) {
            if(requested) record(path,"stream_fallback","fallback","file_mmap",errno,mapped_size,copied,nullptr);
            return {};
        }
        result->data=static_cast<const std::uint8_t*>(address); result->size=static_cast<std::size_t>(mapped_size);
        ::madvise(address,mapped_size,MADV_NORMAL);
        if(requested) {
            struct stat after{};
            if (::fstat(fd.value,&after)!=0) fatal("fstat_file_fallback",errno);
            if (!sameIdentity(before,after)) fatal("identity_changed");
            record(path,"file","fallback",fallback,fallback_error,mapped_size,copied,result.get());
        }
        return result;
#else
        return {};
#endif
    }
    void ready(std::uint64_t retained_bytes) const {
#if defined(__unix__)
        // DONTNEED would discard anonymous contents and replace them with zeros.
        if (anonymous) return;
        ::madvise(const_cast<std::uint8_t*>(data),size,MADV_RANDOM);
        const auto page=std::uint64_t(::sysconf(_SC_PAGESIZE));
        const auto first=(retained_bytes+page-1)/page*page;
        if (first<size) ::madvise(const_cast<std::uint8_t*>(data)+first,size-first,MADV_DONTNEED);
#endif
    }
private:
#if defined(__unix__)
    static bool sameIdentity(const struct stat& a, const struct stat& b) {
        return a.st_dev==b.st_dev && a.st_ino==b.st_ino && a.st_size==b.st_size &&
#if defined(__linux__)
            a.st_mtim.tv_sec==b.st_mtim.tv_sec && a.st_mtim.tv_nsec==b.st_mtim.tv_nsec &&
            a.st_ctim.tv_sec==b.st_ctim.tv_sec && a.st_ctim.tv_nsec==b.st_ctim.tv_nsec;
#else
            a.st_mtime==b.st_mtime && a.st_ctime==b.st_ctime;
#endif
    }
    static void record(const std::filesystem::path& path, const char* actual, const char* outcome,
        const char* reason, int error, std::uint64_t mapped, std::uint64_t copied, const MappedIndexFile* lease) {
        const char* status="unavailable";
        long long huge=-1,rss=-1,private_kib=-1;
        std::uint64_t allocation_begin=0,allocation_end=0,vma_begin=0,vma_end=0;
        unsigned containing_vmas=0;
        bool allocation_complete=false,vma_complete=false;
        long long vma_huge=-1,vma_rss=-1,vma_private=-1;
#if defined(__linux__)
        if (lease) {
            const auto page=::sysconf(_SC_PAGESIZE);
            const auto begin=reinterpret_cast<std::uintptr_t>(lease->data);
            if (page>0 && lease->size<=std::numeric_limits<std::uintptr_t>::max()-begin-std::uint64_t(page)) {
                const auto rounded=(lease->size+std::uint64_t(page)-1)/std::uint64_t(page)*std::uint64_t(page);
                const auto end=begin+rounded;
                allocation_begin=begin; allocation_end=end;
                std::ifstream maps("/proc/self/smaps");
                std::string line;
                std::uint64_t covered=0,h=0,r=0,p=0;
                bool ambiguous=false,complete=true;
                // One current VMA, finalized at the next header or EOF. Keep
                // containing totals separate from exact allocation totals.
                unsigned long current_begin=0,current_end=0,ch=0,cr=0,cc=0,cd=0;
                unsigned fields=0;
                bool duplicate=false;
                const auto flush=[&] {
                    const bool overlap=current_begin<end && current_end>begin;
                    if (!overlap) return;
                    const bool full=current_begin>=begin && current_end<=end;
                    const bool counters=fields==15 && !duplicate;
                    ambiguous |= !full;
                    if(full) { covered+=current_end-current_begin; complete &= counters; h+=ch; r+=cr; p+=cc+cd; }
                    if(current_begin<=begin && current_end>=end) {
                        ++containing_vmas;
                        vma_begin=current_begin; vma_end=current_end;
                        vma_complete=counters;
                        if(counters) { vma_huge=ch; vma_rss=cr; vma_private=cc+cd; }
                    }
                };
                while (std::getline(maps,line)) {
                    unsigned long a,b,kib;
                    if (std::sscanf(line.c_str(),"%lx-%lx",&a,&b)==2) {
                        flush(); current_begin=a; current_end=b;
                        ch=cr=cc=cd=0; fields=0; duplicate=false;
                    } else {
                        unsigned bit=0;
                        if(std::sscanf(line.c_str(),"AnonHugePages: %lu kB",&kib)==1) { bit=1; ch=kib; }
                        else if(std::sscanf(line.c_str(),"Rss: %lu kB",&kib)==1) { bit=2; cr=kib; }
                        else if(std::sscanf(line.c_str(),"Private_Clean: %lu kB",&kib)==1) { bit=4; cc=kib; }
                        else if(std::sscanf(line.c_str(),"Private_Dirty: %lu kB",&kib)==1) { bit=8; cd=kib; }
                        duplicate |= (fields&bit)!=0; fields |= bit;
                    }
                }
                flush();
                if (ambiguous) status="ambiguous_vma";
                else if (maps.eof() && covered==rounded && complete) {
                    status="exact"; huge=h;rss=r;private_kib=p; allocation_complete=true;
                }
                if (!maps.eof() || containing_vmas!=1 || !vma_complete) {
                    vma_begin=vma_end=0; vma_huge=vma_rss=vma_private=-1; vma_complete=false;
                }
            }
        }
#endif
        // Hex path bytes keep the one-line key=value record unambiguous even
        // for whitespace/newlines in a filename. Metrics are -1 unless exact.
        std::string hex; const char digits[]="0123456789abcdef";
        for (unsigned char c : path.string()) { hex+=digits[c>>4]; hex+=digits[c&15]; }
        std::fprintf(stderr,"index_mapping requested=anon_huge actual=%s outcome=%s requested_bytes=%llu mapped_bytes=%llu copied_bytes=%llu reason=%s errno=%d smaps=%s anon_huge_kib=%lld rss_kib=%lld private_kib=%lld path_hex=%s allocation_begin=%llu allocation_end=%llu allocation_counters_complete=%u containing_vmas=%u vma_begin=%llu vma_end=%llu vma_counters_complete=%u vma_anon_huge_kib=%lld vma_rss_kib=%lld vma_private_kib=%lld\n",
            actual,outcome,static_cast<unsigned long long>(mapped),static_cast<unsigned long long>(lease ? lease->size : 0),
            static_cast<unsigned long long>(copied),reason,error,
            status,huge,rss,private_kib,hex.c_str(),
            static_cast<unsigned long long>(allocation_begin),static_cast<unsigned long long>(allocation_end),
            unsigned(allocation_complete),containing_vmas,static_cast<unsigned long long>(vma_begin),
            static_cast<unsigned long long>(vma_end),unsigned(vma_complete),vma_huge,vma_rss,vma_private);
    }
#endif
};

} // namespace krinon::star2711b
