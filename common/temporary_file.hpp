#pragma once

#include <cstdio>
#include <memory>

namespace krinon::star2711b {

// Anonymous spill files close on all exit paths, including worker failures.
struct CloseTemporaryFile {
    void operator()(std::FILE* file) const noexcept { std::fclose(file); }
};
using TemporaryFile = std::unique_ptr<std::FILE, CloseTemporaryFile>;

} // namespace krinon::star2711b
