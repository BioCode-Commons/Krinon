#pragma once

#include <cstdint>
#include <filesystem>
#include <stdexcept>

namespace krinon::star2711b {

struct OutputOptions {
    bool sam = true;
    bool bam_unsorted = false;
    bool bam_sorted = false;
    bool keep_input_order = false;
    bool no_quality = false;
    int compression = 1;
    unsigned sort_threads = 0;
    unsigned bins = 50;
    std::uint64_t sort_memory = 0;
    std::filesystem::path temp_dir;
    enum Stdout { Log, Sam, Unsorted, Sorted, Quant };
    Stdout stdout_mode=Log;
    bool outer_template=false,keep_temp=false;
    std::uint64_t max_record=0;
    void checkRecord(std::uint64_t bytes) const {
        if (max_record && bytes>max_record)
            throw std::length_error("one fragment exceeds --limitOutSAMoneReadBytes");
    }
    bool enabled() const { return sam || bam_sorted || bam_unsorted; }
};

} // namespace krinon::star2711b
