#include "reader.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cstring>
#include <deque>
#include <fstream>
#include <future>
#include <stdexcept>
#include <zlib.h>

namespace krinon::star2711b::bam {
namespace {

[[noreturn]] void invalid() { throw std::runtime_error("invalid or truncated BAM record"); }

template<class T> T number(const char* p) {
    static_assert(std::endian::native==std::endian::little);
    T value;
    std::memcpy(&value,p,sizeof(T));
    return value;
}
std::uint32_t word(const char* p) { return number<std::uint32_t>(p); }

unsigned width(char type) {
    switch (type) {
        case 'A': case 'C': case 'c': return 1;
        case 'S': case 's': return 2;
        case 'I': case 'i': case 'f': return 4;
        case 'd': return 8;
        default: invalid();
    }
}

struct Inflater {
    z_stream stream{};
    Inflater() {
        if (inflateInit2(&stream,31)!=Z_OK) throw std::runtime_error("cannot initialize BGZF decoder");
    }
    ~Inflater() { inflateEnd(&stream); }
};

// Each work item contains whole BGZF blocks. Inflate validates each CRC and
// uncompressed size. An empty EOF block yields no data.
std::string expand(std::string source) {
    Inflater decoder;
    auto& z=decoder.stream;
    std::string dest;
    std::size_t bytes=0;
    for (std::size_t i=0;i<source.size();) {
        const auto n=number<std::uint16_t>(source.data()+i+16)+1u;
        const auto size=word(source.data()+i+n-4);
        if (size>65536) invalid();
        bytes+=size;
        i+=n;
    }
    dest.resize(bytes+1);
    std::size_t out=0;
    for (std::size_t i=0;i<source.size();) {
        const auto n=number<std::uint16_t>(source.data()+i+16)+1u;
        if (inflateReset(&z)!=Z_OK) invalid();
        z.next_in=reinterpret_cast<Bytef*>(source.data()+i);
        z.avail_in=n;
        z.next_out=reinterpret_cast<Bytef*>(dest.data()+out);
        z.avail_out=dest.size()-out;
        if (inflate(&z,Z_FINISH)!=Z_STREAM_END || z.avail_in) invalid();
        out+=z.total_out;
        i+=n;
    }
    if (out!=bytes) invalid();
    dest.resize(out);
    return dest;
}
} // namespace

struct Reader::Input {
    std::ifstream file;
    unsigned depth;
    std::deque<std::future<std::string>> queue;
    std::string data,joined;
    std::size_t offset=0;
    bool end=false;

    Input(const std::filesystem::path& path,unsigned threads)
        : file(path,std::ios::binary),depth(std::clamp(threads,1u,9u)) {
        if (!file) throw std::runtime_error("cannot open BAM file "+path.string());
    }

    bool refill() {
        do {
            while (!end && queue.size()<depth) {
                std::string chunk;
                chunk.reserve(1<<20);
                for (unsigned i=0;i<32;++i) {
                    std::array<char,18> head;
                    file.read(head.data(),head.size());
                    if (file.eof() && !file.gcount()) { end=true; break; }
                    if (!file || std::memcmp(head.data(),"\x1f\x8b\x08\x04",4) ||
                        std::memcmp(head.data()+10,"\x06\0BC\x02\0",6))
                        throw std::runtime_error("invalid BAM BGZF block header");
                    const auto size=number<std::uint16_t>(head.data()+16)+1u;
                    if (size<28) invalid();
                    const auto start=chunk.size();
                    chunk.append(head.data(),head.size());
                    chunk.resize(start+size);
                    if (!file.read(chunk.data()+start+head.size(),size-head.size())) invalid();
                }
                if (!chunk.empty())
                    queue.emplace_back(std::async(depth==1 ? std::launch::deferred : std::launch::async,
                                                  expand,std::move(chunk)));
            }
            if (queue.empty()) return false;
            data=queue.front().get();
            queue.pop_front();
            offset=0;
        } while (data.empty());
        return true;
    }

    std::string_view take(std::size_t count,bool allow_end=false) {
        if (count>(1u<<28)) invalid();
        if (data.size()-offset>=count) {
            offset+=count;
            return {data.data()+offset-count,count};
        }
        joined.assign(data,offset);
        offset=data.size();
        while (joined.size()<count) {
            if (!refill()) {
                if (allow_end && joined.empty()) return {};
                invalid();
            }
            offset=std::min(data.size(),count-joined.size());
            joined.append(data,0,offset);
        }
        return joined;
    }
};

Reader::Reader(const std::filesystem::path& path,unsigned threads)
    :input_(std::make_unique<Input>(path,threads)) {
    auto& in=*input_;
    if (in.take(4)!="BAM\1") invalid();
    header="BAM\1";
    auto size=[&] {
        auto field=in.take(4);
        header+=field;
        return word(field.data());
    };
    header+=in.take(size());
    const auto n=size();
    if (n>10000000) invalid();
    for (unsigned i=0;i<n;++i) {
        auto name=in.take(size());
        if (name.size()<2 || name.back()) invalid();
        header+=name;
        std::string text(name.substr(0,name.size()-1));
        references.push_back({std::move(text),size()});
    }
}
Reader::~Reader()=default;

std::optional<Record> Reader::next() {
    auto& in=*input_;
    const auto first=in.take(4,true);
    if (first.empty()) return {};
    const auto length=word(first.data());
    if (length<32 || length>(1u<<28)) invalid();
    if (in.offset>=4 && first.data()==in.data.data()+in.offset-4 && in.data.size()-in.offset>=length) {
        in.offset+=length;
        return Record({first.data(),4+length});
    }
    std::string data(first);
    data+=in.take(length);
    in.joined=std::move(data);
    return Record(in.joined);
}

Record::Record(std::string_view raw) :bytes(raw) {
    const auto* p=raw.data();
    if (raw.size()<36 || word(p)!=raw.size()-4) invalid();
    reference=word(p+4);
    position=word(p+8);
    const unsigned n=static_cast<unsigned char>(p[12]);
    flags=number<std::uint16_t>(p+18);
    operations=number<std::uint16_t>(p+16);
    length=word(p+20);
    mate_reference=word(p+24);
    mate_position=word(p+28);
    const std::size_t start=36+n+4*operations;
    const auto packed=(std::size_t(length)+1)/2;
    if (!n || start+packed+length>raw.size() || p[35+n]) invalid();
    name=raw.substr(36,n-1);
    sequence=raw.substr(start,packed);
    qualities=raw.substr(start+packed,length);
    auxiliary=raw.substr(start+packed+length);
}

std::uint32_t Record::cigar(unsigned i) const {
    if (i>=operations) invalid();
    return word(bytes.data()+37+name.size()+4*i);
}

std::string Record::samTags() const {
    std::string result;
    auto rest=auxiliary;
    auto append=[&](auto value) {
        char text[48];
        auto [p,e]=std::to_chars(text,text+sizeof(text),value);
        if (e!=std::errc{}) invalid();
        result.append(text,p);
    };
    while (!rest.empty()) {
        if (rest.size()<3) invalid();
        if (!result.empty()) result+='\t';
        result.append(rest.data(),2);
        char type=rest[2];
        result+=':';
        result+=std::string_view("cCsSI").find(type)==std::string_view::npos ? type : 'i';
        result+=':';
        rest.remove_prefix(3);
        if (type=='Z' || type=='H') {
            const auto end=rest.find('\0');
            if (end==rest.npos) invalid();
            result+=rest.substr(0,end);
            rest.remove_prefix(end+1);
            continue;
        }
        const bool array=type=='B';
        unsigned count=1;
        if (array) {
            if (rest.size()<5) invalid();
            result+=type=rest.front();
            count=word(rest.data()+1);
            rest.remove_prefix(5);
        }
        const auto n=width(type);
        if (count>rest.size()/n) invalid();
        for (unsigned i=0;i<count;++i) {
            if (array) result+=',';
            const char* p=rest.data();
            switch (type) {
                case 'A': result+=*p; break;
                case 'c': append(number<std::int8_t>(p)); break;
                case 'C': append(number<std::uint8_t>(p)); break;
                case 's': append(number<std::int16_t>(p)); break;
                case 'S': append(number<std::uint16_t>(p)); break;
                case 'i': append(number<std::int32_t>(p)); break;
                case 'I': append(word(p)); break;
                case 'f': append(number<float>(p)); break;
                case 'd': append(number<double>(p)); break;
                default: invalid();
            }
            rest.remove_prefix(n);
        }
    }
    return result;
}

std::optional<std::int64_t> Record::integer(std::string_view tag) const {
    auto rest=auxiliary;
    while (!rest.empty()) {
        if (rest.size()<3) invalid();
        const bool found=rest.substr(0,2)==tag;
        const auto type=rest[2];
        rest.remove_prefix(3);
        if (type=='Z' || type=='H') {
            const auto n=rest.find('\0');
            if (found || n==rest.npos) invalid();
            rest.remove_prefix(n+1);
        } else if (type=='B') {
            if (found || rest.size()<5) invalid();
            const auto n=5+std::size_t(word(rest.data()+1))*width(rest.front());
            if (n>rest.size()) invalid();
            rest.remove_prefix(n);
        } else {
            const unsigned n=width(type);
            if (n>rest.size()) invalid();
            if (found) {
                const auto* p=rest.data();
                switch (type) {
                    case 'c': return number<std::int8_t>(p);
                    case 'C': return number<std::uint8_t>(p);
                    case 's': return number<std::int16_t>(p);
                    case 'S': return number<std::uint16_t>(p);
                    case 'i': return number<std::int32_t>(p);
                    case 'I': return word(p);
                    default: invalid();
                }
            }
            rest.remove_prefix(n);
        }
    }
    return std::nullopt;
}

} // namespace krinon::star2711b::bam
