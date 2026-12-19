#pragma once

#include <array>
#include <charconv>
#include <cstdint>
#include <ostream>

namespace krinon::star2711b::solo {

// Matrix Market integer entries. A row needs at most 10 + 20 + 10 digits,
// two spaces and a newline. The caller finishes the block before closing.
class MatrixRows {
    std::ostream& out_;
    std::array<char,65536> bytes_;
    std::size_t used_=0;

public:
    explicit MatrixRows(std::ostream& out) : out_(out) {}

    void add(std::uint32_t gene,std::uint64_t cell,std::uint32_t count) {
        if (bytes_.size()-used_<43) flush();
        auto* end=bytes_.data()+bytes_.size();
        auto* p=std::to_chars(bytes_.data()+used_,end,gene).ptr;
        *p++=' ';
        p=std::to_chars(p,end,cell).ptr;
        *p++=' ';
        p=std::to_chars(p,end,count).ptr;
        *p++='\n';
        used_=p-bytes_.data();
    }

    void flush() {
        out_.write(bytes_.data(),used_);
        used_=0;
    }
};

} // namespace krinon::star2711b::solo
