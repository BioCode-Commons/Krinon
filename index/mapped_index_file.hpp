#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>

#if defined(__unix__)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace krinon::star2711b {

// Immutable index tables retain the file mapping through shared leases.
// Loading checks format and size metadata without scanning the payload.
struct MappedIndexFile {
    const std::uint8_t* data=nullptr;
    std::size_t size=0;
    ~MappedIndexFile() {
#if defined(__unix__)
        if (data) ::munmap(const_cast<std::uint8_t*>(data),size);
#endif
    }
    static std::shared_ptr<MappedIndexFile> open(const std::filesystem::path& path,
        std::uint64_t expected_size, std::uint64_t mapped_size = 0, bool on_demand = false) {
#if defined(__unix__)
        auto result=std::make_shared<MappedIndexFile>();
        const int fd=::open(path.c_str(),O_RDONLY|O_CLOEXEC);
        if (fd<0) return {};
        struct stat st{};
        if (::fstat(fd,&st)!=0 || st.st_size<0 || std::uint64_t(st.st_size)!=expected_size) {
            ::close(fd); return {};
        }
        if (!mapped_size) mapped_size = expected_size;
        int flags=MAP_PRIVATE;
#if defined(MAP_POPULATE)
        // Load pages here, as STAR does when reading SA/SAi, rather than move
        // all first-touch I/O into the measured alignment stage.
        if (!on_demand) flags |= MAP_POPULATE;
#endif
        void* address=::mmap(nullptr,mapped_size,PROT_READ,flags,fd,0);
        ::close(fd);
        if (address==MAP_FAILED) return {};
        result->data=static_cast<const std::uint8_t*>(address); result->size=mapped_size;
        // Keep loaded pages available for random SA/SAi access during mapping.
        ::madvise(address,mapped_size,MADV_NORMAL);
        return result;
#else
        return {};
#endif
    }
    void ready(std::uint64_t retained_bytes) const {
#if defined(__unix__)
        ::madvise(const_cast<std::uint8_t*>(data),size,MADV_RANDOM);
        // A v4 file without a trailing guard uses an owned SAi buffer. Release
        // its copied file-backed pages, retaining the SA's guard bytes.
        const auto page=std::uint64_t(::sysconf(_SC_PAGESIZE));
        const auto first=(retained_bytes+page-1)/page*page;
        if (first<size) ::madvise(const_cast<std::uint8_t*>(data)+first,size-first,MADV_DONTNEED);
#endif
    }
};

} // namespace krinon::star2711b
