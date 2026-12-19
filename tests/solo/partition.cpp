#include "../../solo/partition.hpp"

#include <cstdint>
#include <stdexcept>

int main() {
    using krinon::star2711b::solo::Partition;
    Partition<std::uint64_t> partition;
    constexpr std::size_t limit=(1<<20)/sizeof(std::uint64_t);
    for (std::size_t count : {std::size_t{0},limit,limit+1,2*limit+13}) {
        for (std::size_t i=0;i<count;++i) partition.push(i);
        auto rows=partition.take();
        if (rows.size()!=count) throw std::runtime_error("incomplete partition");
        for (std::size_t i=0;i<count;++i)
            if (rows[i]!=i) throw std::runtime_error("unordered partition");
        if (!partition.take().empty()) throw std::runtime_error("retained partition");
    }
    for (std::size_t i=0;i<3*limit+1;++i) partition.push(i);
    std::size_t expected=0;
    partition.drain([&](const auto& rows) {
        for (auto v:rows)
            if (v!=expected++) throw std::runtime_error("unordered spill");
    });
    if (expected!=3*limit+1 || !partition.take().empty())
        throw std::runtime_error("incomplete drain");
}
