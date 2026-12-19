#pragma once

#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace krinon::star2711b::bam {

struct Reference { std::string name; std::uint32_t length; };

// Non-owning view of a complete length-prefixed record in BAM byte order.
class Record {
public:
    explicit Record(std::string_view);
    std::string_view bytes, name, sequence, qualities, auxiliary;
    std::int32_t reference, position, mate_reference, mate_position;
    std::uint16_t flags, operations;
    std::uint32_t length;
    std::uint32_t cigar(unsigned index) const;
    std::string samTags() const;
    std::optional<std::int64_t> integer(std::string_view tag) const;
};

class Reader {
public:
    Reader(const std::filesystem::path&, unsigned threads);
    ~Reader();
    std::vector<Reference> references;
    std::string header;
    std::optional<Record> next(); // View remains valid up to the next call.
private:
    struct Input;
    std::unique_ptr<Input> input_;
};

} // namespace krinon::star2711b::bam
