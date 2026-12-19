#include "fastq_prepare.hpp"
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace krinon::star2711b {

namespace {
char readFilter(std::string_view header,std::size_t end) {
    if (end>=header.size()) return 'N';
    const auto field=header.find_first_not_of(" \t",end);
    return field<header.size() && header.substr(field+1,3)==":Y:" ? 'Y' : 'N';
}

BaseCode encode(char base) {
    switch (base) {
    case 'A': case 'a': return BaseCode::A;
    case 'C': case 'c': return BaseCode::C;
    case 'G': case 'g': return BaseCode::G;
    case 'T': case 't': return BaseCode::T;
    default: return BaseCode::N;
    }
}

} // namespace

PreparedSingleRead prepareSingleFastq(std::string header, std::string raw_sequence,
                           std::string quality, std::uint64_t ordinal, FastqPreparation limits) {
    ClipState clip{};
    const auto sequence=limits.prepare(raw_sequence,0,clip);
    const auto name_end = header.find_first_of(" \t");
    auto name = header.substr(1, name_end == std::string::npos ?
                                   std::string::npos : name_end-1);
    MappingRead read{};
    read.encoded[0].reserve(sequence.size());
    read.encoded[1].reserve(sequence.size());
    read.fragment = FragmentId{0, ordinal};
    read.mates.push_back(PreparedMate{raw_sequence.size(), sequence.size(), clip,
        ReadRange{ReadOffset{0}, ReadOffset{sequence.size()}}, false});
    for (const auto base : sequence) read.encoded[0].push_back(encode(base));
    for (const auto base : read.encoded[0]) {
        const auto code = static_cast<std::uint8_t>(base);
        read.encoded[1].push_back(code < 4 ? static_cast<BaseCode>(code^3) : base);
    }
    read.encoded[2].assign(read.encoded[1].rbegin(), read.encoded[1].rend());
    read.budget = ReadBudget{limits.forLength(sequence.size()), sequence.size(), raw_sequence.size(),
        sequence.size()};
    const auto filter=readFilter(header,name_end);
    RawMate raw{std::move(header), std::move(raw_sequence), quality, {}};
    RawSingleRead original{read.fragment, FastxFormat::Fastq,
                           std::move(raw), filter};
    return PreparedSingleRead{std::move(original), std::move(name), std::move(quality),
                              SingleMappingRead::fromPrepared(std::move(read))};
}


PreparedReadPair preparePairedFastq(std::string header1, std::string raw_sequence1,
                         std::string quality1, std::string header2,
                         std::string raw_sequence2,
                         std::string quality2, std::uint64_t ordinal, FastqPreparation limits) {
    ClipState clip1{},clip2{};
    const auto sequence1=limits.prepare(raw_sequence1,0,clip1);
    const auto sequence2=limits.prepare(raw_sequence2,1,clip2);
    const auto name_end = header1.find_first_of(" \t");
    auto name = header1.substr(1, name_end == std::string::npos ?
                                   std::string::npos : name_end-1);
    MappingRead read{};
    const auto combined_length = sequence1.size()+sequence2.size()+1;
    read.mates.reserve(2);
    read.encoded[0].reserve(combined_length);
    read.encoded[1].reserve(combined_length);
    read.fragment = FragmentId{0, ordinal};
    read.mates.push_back(PreparedMate{raw_sequence1.size(), sequence1.size(), clip1,
        ReadRange{ReadOffset{0}, ReadOffset{sequence1.size()}}, false});
    for (const auto base : sequence1) read.encoded[0].push_back(encode(base));
    read.encoded[0].push_back(BaseCode::MateSpacer);
    for (auto it = sequence2.rbegin(); it != sequence2.rend(); ++it) {
        const auto code = static_cast<std::uint8_t>(encode(*it));
        read.encoded[0].push_back(code < 4 ? static_cast<BaseCode>(code^3) :
                                  BaseCode::N);
    }
    read.mates.push_back(PreparedMate{raw_sequence2.size(), sequence2.size(), clip2,
        ReadRange{ReadOffset{sequence1.size()+1},
                  ReadOffset{read.encoded[0].size()}}, true});
    for (const auto base : read.encoded[0]) {
        const auto code = static_cast<std::uint8_t>(base);
        read.encoded[1].push_back(code < 4 ? static_cast<BaseCode>(code^3) : base);
    }
    read.encoded[2].assign(read.encoded[1].rbegin(), read.encoded[1].rend());
    const auto biological = sequence1.size()+sequence2.size();
    read.budget = ReadBudget{limits.forLength(biological), read.encoded[0].size(),
        raw_sequence1.size()+raw_sequence2.size(), biological};
    const auto filter=readFilter(header1,name_end);
    RawReadPair original{read.fragment, FastxFormat::Fastq,
        {RawMate{std::move(header1), std::move(raw_sequence1), quality1, {}},
         RawMate{std::move(header2), std::move(raw_sequence2), quality2, {}}}, filter};
    return PreparedReadPair{std::move(original), std::move(name), {std::move(quality1), std::move(quality2)},
                            PairedMappingRead::fromPrepared(std::move(read))};
}

} // namespace krinon::star2711b
