#include "genome_load.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <fcntl.h>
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

void manageGenomeCache(const std::filesystem::path& directory, bool preload, bool native) {
    using Path=std::filesystem::path;
    std::vector<Path> paths{directory/"reference.bin",directory/"index.sa"};
    if (native) {
        const char* setting=std::getenv("KRINON_SEED_LOOKUP");
        const std::string_view mode=setting ? setting : "legacy";
        if (mode=="fmd") {
            paths.emplace_back(directory/"krinon-fmd.ext");
            const auto* search=std::getenv("KRINON_FMD_SEARCH");
            if (search && (std::string_view(search)=="jump8" || std::string_view(search)=="forward-key"))
                paths.emplace_back(directory/"krinon-tail8.ext");
        } else paths.emplace_back(directory/(mode=="tail8" ? "krinon-tail8.ext" : "krinon-search.ext"));
    }
    std::vector<char> block(preload ? 4u<<20 : 0);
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
            for (off_t offset=0;offset<info.st_size;) {
                const auto bytes=std::min<off_t>(block.size(),info.st_size-offset);
                const auto got=::pread(file.fd,block.data(),bytes,offset);
                if (got<0 && errno==EINTR) continue;
                if (got<=0) fail(got<0 ? errno : EIO);
                offset+=got;
            }
        } else {
            // The kernel retains pages still in use by concurrent alignments.
            if (int e=::posix_fadvise(file.fd,0,0,POSIX_FADV_DONTNEED)) fail(e);
        }
        std::clog << (preload ? "Preloaded " : "Requested cache release for ") << path
                  << " (" << info.st_size << " bytes)\n";
    }
}

} // namespace krinon::star2711b
