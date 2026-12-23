#pragma once

#include <cstddef>
#include <filesystem>
#include <memory>
#include <stop_token>

namespace krinon::star2711b {

// Byte transport for a regular file. Like gzread, accept transparent input
// and join consecutive gzip members, including records split across members.
class StreamInput {
public:
    StreamInput(const std::filesystem::path&,unsigned decoders,std::stop_token stop);
    ~StreamInput();
    std::size_t read(char* destination, std::size_t capacity);
private:
    struct State;
    std::unique_ptr<State> state_;
};

} // namespace krinon::star2711b
