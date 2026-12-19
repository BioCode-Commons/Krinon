#pragma once

#include <filesystem>
#include <fstream>
#include <iostream>

namespace krinon::star2711b {

// The stream owns the file when writing to disk and borrows only the
// stream buffer when writing to stdout. Never seek or close a pipeline.
class AlignmentTarget final : public std::ostream {
    std::ofstream file_;
public:
    AlignmentTarget() : std::ostream(nullptr) {}
    void open(const std::filesystem::path& path,bool standard_output) {
        if (standard_output) rdbuf(std::cout.rdbuf());
        else {
            file_.open(path,std::ios::binary);
            if (!file_) throw std::runtime_error("cannot open "+path.string());
            rdbuf(file_.rdbuf());
        }
        exceptions(std::ios::badbit | std::ios::failbit);
    }
    void close() {
        flush();
        if (file_.is_open()) {
            file_.close();
            if (!file_) setstate(std::ios::failbit);
        }
    }
    void cancel() noexcept {
        exceptions(std::ios::goodbit);
        if (file_.is_open()) file_.close();
    }
};

} // namespace krinon::star2711b
