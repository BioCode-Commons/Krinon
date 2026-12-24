#include "genome_load.hpp"
#include "../index/sparse_uniqueness.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <fcntl.h>
#include <future>
#include <iostream>
#include <stdexcept>
#include <system_error>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

namespace krinon::star2711b {

GenomeLoad parseGenomeLoad(std::string_view mode) {
    if (mode=="NoSharedMemory") return GenomeLoad::NoSharedMemory;
    if (mode=="LoadAndKeep") return GenomeLoad::LoadAndKeep;
    if (mode=="LoadAndRemove") return GenomeLoad::LoadAndRemove;
    if (mode=="LoadAndExit") return GenomeLoad::LoadAndExit;
    if (mode=="Remove") return GenomeLoad::Remove;
    throw std::invalid_argument("invalid --genomeLoad");
}

void manageGenomeCache(const std::filesystem::path& directory, bool preload, bool native,
                       unsigned threads, bool capped) {
    using Path=std::filesystem::path;
    std::vector<Path> paths{directory/"reference.bin",directory/"index.sa"};
    if (native) {
        const char* setting=std::getenv("KRINON_SEED_LOOKUP");
        const std::string_view mode=setting && !capped ? setting : "legacy";
        if (mode=="fmd") {
            paths.emplace_back(directory/"krinon-fmd.ext");
            const auto* search=std::getenv("KRINON_FMD_SEARCH");
            if (search && (std::string_view(search)=="jump8" || std::string_view(search)=="forward-key"))
                paths.emplace_back(directory/"krinon-tail8.ext");
        } else if (mode=="tail8") {
            paths.emplace_back(directory/"krinon-tail8.ext");
        } else {
            paths.emplace_back(directory/"krinon-search.ext");
            const auto* sparse=std::getenv("KRINON_SPARSE_INDEX");
            const auto sidecar=directory/SparseUniqueness::filename;
            std::error_code ec;
            if (!capped && (!sparse || std::string_view(sparse)!="0") &&
                std::filesystem::is_regular_file(sidecar,ec))
                paths.emplace_back(sidecar);
        }
    }
    for (const auto& path:paths) {
        struct File { int fd; ~File(){ if (fd>=0) ::close(fd); } };
        const File file{::open(path.c_str(),O_RDONLY|O_CLOEXEC|O_NONBLOCK)};
        const auto fail=[&](int error) { throw std::system_error(error,std::generic_category(),path.string()); };
        if (file.fd<0) fail(errno);
        struct stat info{};
        if (::fstat(file.fd,&info)!=0) fail(errno);
        if (!S_ISREG(info.st_mode) || info.st_size<=0)
            throw std::runtime_error("invalid index file: "+path.string());
        if (preload) {
            // WILLNEED alone is advisory and typically covers only the first
            // few MiB. Read every page, with bounded temporary storage.
            ::posix_fadvise(file.fd,0,0,POSIX_FADV_SEQUENTIAL);
            // Give each worker consecutive whole blocks. pread does not
            // advance a shared offset. Temporary storage is bounded per worker.
            constexpr off_t chunk=4u<<20;
            const auto blocks=(info.st_size-1)/chunk+1;
            const unsigned parts=std::min<off_t>(std::clamp(threads,1u,32u),(blocks+15)/16);
            auto read=[&](unsigned part) {
                std::vector<char> block(std::min(chunk,info.st_size));
                off_t offset=(blocks*part/parts)*chunk;
                const auto end=part+1==parts ? info.st_size : (blocks*(part+1)/parts)*chunk;
                while (offset<end) {
                    const auto bytes=std::min(chunk,end-offset);
                    const auto got=::pread(file.fd,block.data(),bytes,offset);
                    if (got<0 && errno==EINTR) continue;
                    if (got<=0) fail(got<0 ? errno : EIO);
                    offset+=got;
                }
            };
            std::vector<std::future<void>> jobs;
            for (unsigned part=1;part<parts;++part)
                jobs.push_back(std::async(std::launch::async,read,part));
            read(0);
            for (auto& job:jobs) job.get();
        } else {
            // The kernel retains pages still in use by concurrent alignments.
            if (int e=::posix_fadvise(file.fd,0,0,POSIX_FADV_DONTNEED)) fail(e);
        }
        std::clog << (preload ? "Preloaded " : "Requested cache release for ") << path
                  << " (" << info.st_size << " bytes)\n";
    }
}

} // namespace krinon::star2711b
