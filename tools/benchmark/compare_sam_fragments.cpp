// Exact all-field comparison of QNAME-sorted SAM streams, with bounded memory.
// Inputs may be inherited /proc/self/fd paths from external GNU sort processes.
#include <algorithm>
#include <cstdint>
#include <charconv>
#include <cstring>
#include <memory>
#include <string_view>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
std::string json(const std::string& value) {
    std::string out = "\"";
    constexpr char hex[] = "0123456789abcdef";
    for (unsigned char c : value) {
        if (c == '"' || c == '\\') { out += '\\'; out += c; }
        else if (c < 32) { out += "\\u00"; out += hex[c >> 4]; out += hex[c & 15]; }
        else out += c;
    }
    return out + '"';
}
std::string normalize(const std::string& row) {
    std::size_t pos = 0;
    for (int i = 0; i < 11; ++i) {
        const auto next = row.find('\t', pos);
        if (next == std::string::npos) {
            if (i != 10) throw std::runtime_error("short SAM record");
            return row;
        }
        pos = next + 1;
    }
    std::vector<std::string> tags;
    const auto prefix = row.substr(0, pos - 1);
    while (pos < row.size()) {
        const auto end = row.find('\t', pos);
        tags.push_back(row.substr(pos, end == std::string::npos ? end : end - pos));
        if (end == std::string::npos) break;
        pos = end + 1;
    }
    std::sort(tags.begin(), tags.end());
    auto out = prefix;
    for (const auto& tag : tags) out += '\t' + tag;
    return out;
}
class Groups {
public:
    explicit Groups(const char* path) : in(path) {
        if (!in) throw std::runtime_error("cannot open SAM input");
        read(); next();
    }
    void next() {
        rows.clear();
        name = pending.empty() ? std::string{} : pending.substr(0, pending.find('\t'));
        if (name.empty()) return;
        if (!previous.empty() && name <= previous) throw std::runtime_error("SAM groups are not sorted");
        previous = name;
        do {
            rows.push_back(std::move(pending));
            ++records;
            read();
        } while (!pending.empty() && pending.substr(0, pending.find('\t')) == name);
    }
    std::string name;
    std::vector<std::string> rows;
    std::uint64_t records = 0;
private:
    void read() {
        pending.clear();
        while (std::getline(in, pending)) {
            if (pending.empty()) throw std::runtime_error("empty SAM record");
            if (pending[0] == '@') continue;
            if (std::count(pending.begin(), pending.end(), '\t') < 10) throw std::runtime_error("short SAM record");
            return;
        }
        if (in.bad()) throw std::runtime_error("SAM read error");
        pending.clear();
    }
    std::ifstream in;
    std::string pending, previous;
};
void rowsJson(std::ostream& out, const std::vector<std::string>& rows) {
    out << '[';
    for (std::size_t i = 0; i < rows.size(); ++i) { if (i) out << ','; out << json(rows[i]); }
    out << ']';
}
}
int verifyFastq(const char* path, const char* accession, const char* expected_count, const char* output,
                const char* wanted_path = nullptr, const char* extracted_path = nullptr) {
    std::vector<char> buffer(1 << 20);
    std::ifstream in;
    in.rdbuf()->pubsetbuf(buffer.data(), buffer.size());
    in.open(path);
    if (!in) throw std::runtime_error("cannot open FASTQ input");
    const std::string prefix = std::string("@") + accession + ".";
    std::vector<std::uint64_t> wanted;
    std::ofstream extracted;
    if (wanted_path) {
        std::ifstream ids(wanted_path);
        if (!ids) throw std::runtime_error("cannot open requested fragment IDs");
        std::uint64_t id;
        while (ids >> id) wanted.push_back(id);
        if (!ids.eof()) throw std::runtime_error("invalid fragment ID list");
        std::sort(wanted.begin(), wanted.end());
        wanted.erase(std::unique(wanted.begin(), wanted.end()), wanted.end());
        extracted.open(extracted_path);
        if (!extracted) throw std::runtime_error("cannot open extracted FASTQ");
    }
    std::size_t next = 0;
    std::string name, sequence, plus, quality;
    std::uint64_t count = 0;
    while (std::getline(in, name)) {
        if (!std::getline(in, sequence) || !std::getline(in, plus) || !std::getline(in, quality) ||
            plus.empty() || plus[0] != '+' || sequence.size() != quality.size())
            throw std::runtime_error("malformed/truncated FASTQ");
        if (!name.starts_with(prefix)) throw std::runtime_error("unexpected FASTQ accession");
        const auto stop = name.find_first_of(" \t");
        const auto end = name.data() + (stop == std::string::npos ? name.size() : stop);
        std::uint64_t ordinal = 0;
        const auto parsed = std::from_chars(name.data() + prefix.size(), end, ordinal);
        if (parsed.ec != std::errc{} || parsed.ptr != end || ordinal != ++count)
            throw std::runtime_error("FASTQ names are not unique consecutive fragment ordinals");
        if (next < wanted.size() && count == wanted[next]) {
            extracted << name << '\n' << sequence << '\n' << plus << '\n' << quality << '\n';
            ++next;
        }
    }
    if (next != wanted.size()) throw std::runtime_error("requested FASTQ fragments were not found");
    if (wanted_path) {
        extracted.flush();
        if (!extracted) throw std::runtime_error("extracted FASTQ write error");
    }
    if (in.bad() || count != std::stoull(expected_count)) throw std::runtime_error("FASTQ count/read error");
    std::ofstream out(output);
    out << "{\"input\":" << json(path) << ",\"accession\":" << json(accession)
        << ",\"fragments\":" << count << ",\"unique_consecutive_names\":true}\n";
    out.flush();
    if (!out) throw std::runtime_error("cannot write FASTQ identity verification");
    return 0;
}
namespace {
// Exact ordinal indexing avoids sorting hundreds of GB of SAM. The index stores
// offsets, never hashes or truncated records; every differing group is compared
// byte-for-byte after the same permitted tag-order normalization.
class MappedSam {
public:
    explicit MappedSam(const char* path) {
        const int fd = ::open(path, O_RDONLY);
        if (fd < 0) throw std::runtime_error("cannot open indexed SAM input");
        struct stat info{};
        if (::fstat(fd, &info) != 0 || info.st_size < 0) { ::close(fd); throw std::runtime_error("cannot stat SAM input"); }
        size = static_cast<std::size_t>(info.st_size);
        if (size) {
            auto* mapping = ::mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
            if (mapping == MAP_FAILED) { ::close(fd); throw std::runtime_error("cannot map SAM input"); }
            data = static_cast<const char*>(mapping);
        }
        ::close(fd);
    }
    ~MappedSam() { if (size) ::munmap(const_cast<char*>(data), size); }
    MappedSam(const MappedSam&) = delete;
    MappedSam& operator=(const MappedSam&) = delete;
    const char* data = nullptr;
    std::size_t size = 0;
};
class OrdinalIndex {
    static constexpr std::uint64_t none = UINT64_MAX;
    static constexpr unsigned page_bits = 18;
    static constexpr std::uint64_t page_size = 1ULL << page_bits;
    struct Record { std::uint64_t offset, next; std::uint32_t length; };
public:
    OrdinalIndex(const char* path, std::string_view accession, std::uint64_t count)
        : mapped(path), heads(count, none) {
        const std::string prefix = std::string(accession) + '.';
        for (std::size_t offset = 0; offset < mapped.size;) {
            const auto* start = mapped.data + offset;
            const auto* newline = static_cast<const char*>(std::memchr(start, '\n', mapped.size - offset));
            const auto length = newline ? std::size_t(newline - start) : mapped.size - offset;
            const auto next_offset = offset + length + (newline != nullptr);
            if (!length) throw std::runtime_error("empty SAM record");
            if (*start == '@') { offset = next_offset; continue; }
            const std::string_view row(start, length);
            if (!row.starts_with(prefix) || std::count(row.begin(), row.end(), '\t') < 10)
                throw std::runtime_error("invalid accession or SAM record");
            const auto tab = row.find('\t');
            if (tab == std::string_view::npos || tab <= prefix.size() ||
                (tab - prefix.size() > 1 && row[prefix.size()] == '0'))
                throw std::runtime_error("noncanonical fragment ordinal");
            std::uint64_t id = 0;
            const auto parsed = std::from_chars(start + prefix.size(), start + tab, id);
            if (parsed.ec != std::errc{} || parsed.ptr != start + tab || id == 0 || id > count || length > UINT32_MAX)
                throw std::runtime_error("fragment ordinal or SAM record length outside index range");
            if ((records & (page_size - 1)) == 0) pages.emplace_back(new Record[page_size]);
            pages.back()[records & (page_size - 1)] = {offset, heads[id - 1], static_cast<std::uint32_t>(length)};
            heads[id - 1] = records++;
            offset = next_offset;
        }
    }
    bool contains(std::uint64_t ordinal) const { return heads[ordinal] != none; }
    void rows(std::uint64_t ordinal, std::vector<std::string_view>& out) const {
        out.clear();
        for (auto id = heads[ordinal]; id != none;) {
            const auto& record = pages[id >> page_bits][id & (page_size - 1)];
            out.emplace_back(mapped.data + record.offset, record.length);
            id = record.next;
        }
        std::sort(out.begin(), out.end());
    }
    std::uint64_t records = 0;
private:
    MappedSam mapped;
    std::vector<std::uint64_t> heads;
    std::vector<std::unique_ptr<Record[]>> pages;
};
void viewsJson(std::ostream& out, const std::vector<std::string_view>& rows) {
    out << '[';
    for (std::size_t i = 0; i < rows.size(); ++i) { if (i) out << ','; out << json(std::string(rows[i])); }
    out << ']';
}
int compareIndexed(const char* left, const char* right, const char* accession, const char* count_text,
                   const char* summary_path, const char* details_path) {
    const auto count = std::stoull(count_text);
    OrdinalIndex a(left, accession, count);
    std::cerr << "indexed reference records=" << a.records << '\n';
    OrdinalIndex b(right, accession, count);
    std::cerr << "indexed alternative records=" << b.records << '\n';
    std::ofstream summary(summary_path), details(details_path);
    if (!summary || !details) throw std::runtime_error("cannot open indexed comparison output");
    std::vector<std::string_view> aa, bb;
    aa.reserve(32); bb.reserve(32);
    std::uint64_t groups = 0, different = 0;
    for (std::uint64_t i = 0; i < count; ++i) {
        if (!a.contains(i) && !b.contains(i)) continue;
        ++groups;
        a.rows(i, aa); b.rows(i, bb);
        if (aa == bb) continue;
        std::vector<std::string> na, nb;
        for (const auto row : aa) na.push_back(normalize(std::string(row)));
        for (const auto row : bb) nb.push_back(normalize(std::string(row)));
        std::sort(na.begin(), na.end()); std::sort(nb.begin(), nb.end());
        if (na == nb) continue;
        ++different;
        const auto name = json(std::string(accession) + '.' + std::to_string(i + 1));
        details << "{\"reference_name\":" << (aa.empty() ? "null" : name)
            << ",\"alternative_name\":" << (bb.empty() ? "null" : name) << ",\"reference\":";
        viewsJson(details, aa); details << ",\"alternative\":"; viewsJson(details, bb); details << "}\n";
    }
    summary.precision(17);
    summary << "{\"groups\":" << groups << ",\"input_fragments\":" << count
        << ",\"reference_records\":" << a.records << ",\"alternative_records\":" << b.records
        << ",\"full_multiset_different_groups\":" << different
        << ",\"full_multiset_difference_rate\":" << (count ? double(different) / count : 0)
        << ",\"threshold_passed\":" << (different <= count / 1000 ? "true" : "false")
        << ",\"grouping\":\"canonical_accession_ordinal\"}\n";
    summary.flush(); details.flush();
    if (!summary || !details) throw std::runtime_error("indexed comparison write error");
    return different <= count / 1000 ? 0 : 1;
}
}

int main(int argc, char** argv) {
    if (argc != 6 && !(argc == 8 && (std::string_view(argv[1]) == "--extract-fastq" || std::string_view(argv[1]) == "--indexed"))) { std::cerr << "Usage: compare-sam-fragments SORTED_REF SORTED_NEW INPUT_FRAGMENTS SUMMARY_JSON DIFFERENCES_JSONL\n"; return 2; }
    try {
        if (std::string_view(argv[1]) == "--indexed") return compareIndexed(argv[2], argv[3], argv[4], argv[5], argv[6], argv[7]);
        if (std::string_view(argv[1]) == "--extract-fastq") return verifyFastq(argv[2], argv[3], argv[4], argv[7], argv[5], argv[6]);
        if (std::string_view(argv[1]) == "--verify-fastq") return verifyFastq(argv[2], argv[3], argv[4], argv[5]);
        const auto count = std::stoull(argv[3]);
        Groups a(argv[1]), b(argv[2]);
        std::ofstream summary(argv[4]), details(argv[5]);
        if (!summary || !details) throw std::runtime_error("cannot open comparison output");
        std::uint64_t groups = 0, different = 0;
        const std::vector<std::string> empty;
        while (!a.name.empty() || !b.name.empty()) {
            const bool use_a = !a.name.empty() && (b.name.empty() || a.name <= b.name);
            const bool use_b = !b.name.empty() && (a.name.empty() || b.name <= a.name);
            const auto& left = use_a ? a.rows : empty;
            const auto& right = use_b ? b.rows : empty;
            ++groups;
            if (left != right) {
                auto normalized_a = left, normalized_b = right;
                for (auto& row : normalized_a) row = normalize(row);
                for (auto& row : normalized_b) row = normalize(row);
                std::sort(normalized_a.begin(), normalized_a.end());
                std::sort(normalized_b.begin(), normalized_b.end());
                if (normalized_a != normalized_b) {
                    ++different;
                    details << "{\"reference_name\":" << (use_a ? json(a.name) : "null")
                        << ",\"alternative_name\":" << (use_b ? json(b.name) : "null") << ",\"reference\":";
                    rowsJson(details, left); details << ",\"alternative\":"; rowsJson(details, right); details << "}\n";
                }
            }
            if (use_a) a.next();
            if (use_b) b.next();
        }
        if (groups > count) throw std::runtime_error("fragment union exceeds the input denominator");
        summary.precision(17);
        summary << "{\"groups\":" << groups << ",\"input_fragments\":" << count
            << ",\"reference_records\":" << a.records << ",\"alternative_records\":" << b.records
            << ",\"full_multiset_different_groups\":" << different
            << ",\"full_multiset_difference_rate\":" << (count ? double(different) / count : 0)
            << ",\"threshold_passed\":" << (different <= count / 1000 ? "true" : "false") << "}\n";
        summary.flush(); details.flush();
        if (!summary || !details) throw std::runtime_error("comparison output write error");
        return different <= count / 1000 ? 0 : 1;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 2; }
}
