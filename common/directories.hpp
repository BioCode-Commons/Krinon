#pragma once

#include <cerrno>
#include <filesystem>
#include <sys/stat.h>
#include <system_error>

namespace krinon::star2711b {

// Set once by command-line parsing, before any worker starts. mkdir applies
// the user's umask. Existing directories and ordinary files are untouched.
inline mode_t runDirectoryMode=0700;

inline void createRunDirectories(const std::filesystem::path& path,std::error_code& error) {
    error.clear();
    if (::mkdir(path.c_str(),runDirectoryMode)==0) return;
    auto failure=errno;
    if (failure==ENOENT) {
        const auto parent=path.parent_path();
        if (!parent.empty() && parent!=path) {
            createRunDirectories(parent,error);
            if (error) return;
            if (::mkdir(path.c_str(),runDirectoryMode)==0) return;
            failure=errno;
        }
    }
    if (failure==EEXIST && std::filesystem::is_directory(path,error)) return;
    error={failure,std::generic_category()};
}

inline void createRunDirectories(const std::filesystem::path& path) {
    std::error_code error;
    createRunDirectories(path,error);
    if (error) throw std::filesystem::filesystem_error("cannot create output directory",path,error);
}

} // namespace krinon::star2711b
