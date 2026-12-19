#include "bgzf.hpp"

#include <algorithm>
#include <cstring>
#include <stdexcept>

namespace krinon::star2711b {

BgzfEncoder::BgzfEncoder(int level) {
    if (deflateInit2(&stream_, level, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK)
        throw std::runtime_error("cannot initialize BGZF compressor");
}
BgzfEncoder::~BgzfEncoder() { deflateEnd(&stream_); }

void BgzfEncoder::compress(std::string_view src, std::string& out) {
    constexpr unsigned char header[] = {31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,0,0};
    constexpr std::size_t block = 65280;
    out.clear();
    out.reserve(src.size() + (src.size()/block+1)*256);
    while (!src.empty()) {
        const auto n = std::min(block, src.size());
        const auto begin = out.size();
        out.resize(begin + 65536);
        char* p = out.data()+begin;
        std::memcpy(p, header, sizeof(header));
        if (deflateReset(&stream_) != Z_OK) throw std::runtime_error("BGZF reset failed");
        stream_.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(src.data()));
        stream_.avail_in = n;
        stream_.next_out = reinterpret_cast<Bytef*>(p+18);
        stream_.avail_out = 65536-26;
        if (deflate(&stream_, Z_FINISH) != Z_STREAM_END || stream_.avail_in)
            throw std::runtime_error("BGZF compressed block overflow");
        const auto size = 26 + stream_.total_out;
        p[16] = char(size-1);
        p[17] = char((size-1)>>8);
        const auto crc = crc32(0, reinterpret_cast<const Bytef*>(src.data()), n);
        for (unsigned i=0; i<4; ++i) {
            p[size-8+i] = char(crc >> (8*i));
            p[size-4+i] = char(n >> (8*i));
        }
        out.resize(begin+size);
        src.remove_prefix(n);
    }
}
std::string_view BgzfEncoder::eof() {
    static constexpr unsigned char data[] = {31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0,27,0,
                                            3,0,0,0,0,0,0,0,0,0};
    return {reinterpret_cast<const char*>(data),sizeof(data)};
}

} // namespace krinon::star2711b
