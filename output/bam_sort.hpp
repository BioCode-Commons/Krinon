#pragma once

#include "sink.hpp"

namespace krinon::star2711b {

// The input is already binary. The sorter owns only its private scratch tree.
class BamSort {
public:
    BamSort(const std::filesystem::path& target, const OutputOptions&, const ReferenceMetadata&, unsigned threads);
    ~BamSort();
    void begin(std::string_view header);
    void add(const OutputBatch&);
    void finish(const SortedTags& tags={});
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace krinon::star2711b
