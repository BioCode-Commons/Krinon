#pragma once

#include <string>
#include <string_view>
#include <zlib.h>

namespace krinon::star2711b {

// Each compressor is local to a producer. Compressed streams concatenate
// verbatim; only the owner of the complete file writes the EOF block.
class BgzfEncoder {
public:
    explicit BgzfEncoder(int level);
    ~BgzfEncoder();
    BgzfEncoder(const BgzfEncoder&) = delete;
    BgzfEncoder& operator=(const BgzfEncoder&) = delete;
    void compress(std::string_view, std::string&);
    static std::string_view eof();
private:
    z_stream stream_{};
};

} // namespace krinon::star2711b
