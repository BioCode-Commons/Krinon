#include "bam_codec.hpp"

#include <algorithm>
#include <charconv>
#include <bit>
#include <climits>
#include <stdexcept>

namespace krinon::star2711b {
namespace {
void store32(char* p, std::uint32_t v) {
    for (unsigned i = 0; i < 4; ++i) p[i] = char(v >> (8*i));
}
void word(std::string& s, std::uint32_t v) {
    const auto i = s.size();
    s.resize(i+4);
    store32(s.data()+i, v);
}
unsigned bin(std::int32_t pos, std::uint64_t span) {
    if (pos < 0) return 4680;
    const auto end = pos + std::max<std::uint64_t>(1, span) - 1;
    for (unsigned shift=14, offset=4681; offset; shift+=3, offset>>=3)
        if ((unsigned(pos)>>shift) == (end>>shift)) return offset + (unsigned(pos)>>shift);
    return 0;
}
constexpr auto bases = [] {
    std::array<unsigned char, 256> codes{};
    codes.fill(15);
    constexpr std::string_view letters = "=ACMGRSVTWYHKDBN";
    for (unsigned i = 0; i < letters.size(); ++i) {
        codes[letters[i]] = i;
        if (i) codes[letters[i] + 32] = i;
    }
    return codes;
}();
std::int64_t integer(std::string_view value) {
    std::int64_t x{};
    auto [p,e] = std::from_chars(value.data(), value.data()+value.size(), x);
    if (e != std::errc{} || p != value.data()+value.size())
        throw std::invalid_argument("invalid BAM integer");
    return x;
}
void number(std::string& dst, std::int64_t x, char type) {
    auto types = std::string_view("cCsSiI");
    auto n = types.find(type);
    if (n == types.npos) throw std::invalid_argument("invalid BAM numeric type");
    unsigned bytes = 1u << (n/2);
    auto bits = std::uint64_t(x);
    for (unsigned j = 0; j < bytes; ++j) dst += char(bits >> (8*j));
}
void auxiliary(std::string& dst, const SamAuxField& field) {
    dst.append(field.tag.data(), 2);
    const std::string_view text = field.encoded_value;
    switch (field.type) {
    case 'i': {
        const auto x = integer(text);
        if (x < INT32_MIN || x > UINT32_MAX) throw std::out_of_range("BAM integer overflow");
        const char type = x < 0 ? (x >= -127 ? 'c' : x >= -32767 ? 's' : 'i')
                                : (x <= 255 ? 'C' : x <= 65535 ? 'S' : 'I');
        dst += type;
        number(dst, x, type);
        break;
    }
    case 'f': {
        float value;
        const auto [end,error]=std::from_chars(text.data(),text.data()+text.size(),value);
        if (error!=std::errc{} || end!=text.end()) throw std::invalid_argument("invalid BAM float tag");
        dst+='f';
        word(dst,std::bit_cast<std::uint32_t>(value));
        break;
    }
    case 'A':
        if (text.size() != 1) throw std::invalid_argument("invalid BAM character tag");
        dst += 'A'; dst += text.front();
        break;
    case 'Z': case 'H':
        dst += field.type; dst += text; dst += '\0';
        break;
    case 'B': {
        if (text.size() < 3 || text[1] != ',') throw std::invalid_argument("invalid BAM array");
        dst += 'B'; dst += text[0];
        word(dst, std::count(text.begin(), text.end(), ','));
        for (std::size_t i=2;;) {
            const auto comma = text.find(',', i);
            number(dst, integer(text.substr(i, comma-i)), text.front());
            if (comma == text.npos) break;
            i = comma+1;
        }
        break;
    }
    default: throw std::invalid_argument("unsupported BAM auxiliary field");
    }
}
} // namespace

BamCodec::BamCodec(const ReferenceMetadata& reference) : reference_(reference) {
    for (const auto& c : reference_.chromosomes) {
        if (c.length > INT32_MAX || c.name.size() >= INT32_MAX)
            throw std::out_of_range("reference exceeds BAM coordinate range");
        names_.emplace(c.name, names_.size());
    }
}

std::string BamCodec::header(std::string_view sam, bool coordinate) const {
    std::string text(sam);
    if (coordinate) {
        const auto end = text.find('\n');
        const auto so = text.find("\tSO:");
        if (so < end) text.erase(so, text.find_first_of("\t\n", so+1)-so);
        text.insert(text.find('\n'), "\tSO:coordinate");
    }
    std::string dst("BAM\1", 4);
    word(dst, text.size());
    dst += text;
    word(dst, reference_.chromosomes.size());
    for (const auto& c : reference_.chromosomes) {
        word(dst, c.name.size()+1);
        dst += c.name;
        dst += '\0';
        word(dst, c.length);
    }
    return dst;
}

std::uint64_t BamCodec::append(std::string& dst, const SamRecord& r, bool no_quality) const {
    const auto start = dst.size();
    const auto length = r.sequence == "*" ? 0 : r.sequence.size();
    if (r.qname.size() > 254 || r.cigar.size() > 65535 || length > INT32_MAX ||
        r.position_1based > INT32_MAX || r.mate_position_1based > INT32_MAX ||
        r.template_length < INT32_MIN || r.template_length > INT32_MAX)
        throw std::out_of_range("alignment exceeds BAM field limits");
    const auto ref = r.rname == "*" ? -1 : names_.at(r.rname);
    const auto mate = r.rnext == "=" ? ref : r.rnext == "*" ? -1 : names_.at(r.rnext);
    const auto pos = std::int32_t(r.position_1based) - 1;
    dst.resize(start+36);
    dst += r.qname;
    dst += '\0';
    std::uint64_t span = 0;
    for (auto op : r.cigar) {
        constexpr std::string_view operations = "MIDNSHP=X";
        const auto code = operations.find(op.operation);
        if (code == operations.npos || op.length > 0xfffffff)
            throw std::out_of_range("invalid BAM CIGAR operation");
        word(dst, (op.length << 4) | code);
        if (code == 0 || code == 2 || code == 3 || code >= 7) span += op.length;
    }
    const auto seq = dst.size(), qual = seq + (length+1)/2;
    dst.resize(qual+length);
    const auto* s = reinterpret_cast<const unsigned char*>(r.sequence.data());
    std::size_t i=0;
    for (; i+1<length; i+=2) dst[seq+i/2] = char((bases[s[i]]<<4) | bases[s[i+1]]);
    if (i<length) dst[seq+i/2] = char(bases[s[i]]<<4);
    if (no_quality || r.quality == "*") std::fill_n(dst.data()+qual, length, char(255));
    else {
        if (r.quality.size()!=length) throw std::invalid_argument("BAM sequence and quality lengths differ");
        for (i=0; i<length; ++i) dst[qual+i] = char(r.quality[i]-33);
    }
    for (const auto& field : r.tags) auxiliary(dst, field);
    auto* core = dst.data()+start;
    store32(core, dst.size()-start-4);
    store32(core+4, ref);
    store32(core+8, pos);
    store32(core+12, (bin(pos, span)<<16) | (unsigned(r.mapq)<<8) | (r.qname.size()+1));
    store32(core+16, (unsigned(r.flag)<<16) | r.cigar.size());
    store32(core+20, length);
    store32(core+24, mate);
    store32(core+28, std::int32_t(r.mate_position_1based)-1);
    store32(core+32, r.template_length);
    return (std::uint64_t(std::uint32_t(ref))<<32) | std::uint32_t(pos);
}

} // namespace krinon::star2711b
