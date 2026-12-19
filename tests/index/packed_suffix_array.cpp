#include "../../index/packed_suffix_array.hpp"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <vector>

using krinon::star2711b::PackedSuffixArray;

int main() {
    try {
        for (const std::uint8_t width :
             {1, 2, 7, 8, 9, 15, 16, 25, 31, 32, 33, 34, 40, 57, 63, 64}) {
            const std::uint64_t physical = width == 64 ?
                std::numeric_limits<std::uint64_t>::max() :
                std::uint64_t{1} << width;
            std::vector<std::uint64_t> values(257);
            for (std::size_t i = 0; i < values.size(); ++i)
                values[i] = i%3 == 0 ? physical-1 : (i*104729)%physical;
            const PackedSuffixArray packed(values, physical);
            auto workspace=values;
            workspace.insert(workspace.begin(),physical);
            const auto chunks=PackedSuffixArray::consume(std::move(workspace),1,physical,2);
            if (!std::ranges::equal(chunks.packedBytes(),packed.packedBytes()))
                throw std::runtime_error("chunked suffix packing differs");
            std::vector<std::uint8_t> expected((values.size()*width+7)/8, 0);
            for (std::size_t rank = 0; rank < values.size(); ++rank)
                for (unsigned bit = 0; bit < width; ++bit)
                    if ((values[rank] >> bit) & 1)
                        expected[(rank*width+bit)/8] |=
                            std::uint8_t{1} << ((rank*width+bit)%8);
            // Every starting offset and short tail, including nonzero guard
            // bytes below, must decode exactly like scalar random access.
            for (std::size_t first=0; first<values.size(); ++first) {
                auto generic=packed.reader<0>(first);
                for (auto i=first; i<values.size(); ++i)
                    if (generic.next()!=values[i]) throw std::runtime_error("generic reader differs");
                if (width==33) {
                    auto sequential=packed.reader<33>(first);
                    for (auto i=first; i<values.size(); ++i)
                        if (sequential.next()!=values[i]) throw std::runtime_error("33-bit reader differs");
                }
            }
            if (packed.bitWidth() != width ||
                packed.packedBytes().size() != (values.size()*width+7)/8 ||
                !std::ranges::equal(packed.packedBytes(), expected) ||
                !std::ranges::equal(packed, values))
                throw std::runtime_error("packed SA round trip differs");
            if (width > 32 && width < 64 &&
                packed.packedBytes().size() >= values.size()*sizeof(std::uint64_t))
                throw std::runtime_error("wide SA was stored as 64-bit entries");
            auto writable=PackedSuffixArray::zeroed(values.size(),width);
            for (std::size_t i=values.size();i-->0;) writable.set(i,values[i]);
            // Overwriting must clear old bits without modifying adjacent ranks.
            for (std::size_t i=0;i<values.size();i+=2) writable.set(i,0);
            for (std::size_t i=0;i<values.size();++i)
                if (writable[i]!=(i%2 ? values[i] : 0))
                    throw std::runtime_error("random packed writes corrupted neighboring ranks");
            const auto encoded = packed.packedBytes();
            auto owner=std::make_shared<std::vector<std::uint8_t>>(encoded.begin(),encoded.end());
            // Mapped extension tables use the next metadata header as their
            // readable guard; those bytes need not be zero.
            owner->resize(owner->size()+7,0xa5);
            auto view=PackedSuffixArray::fromView(width,values.size(),*owner,owner);
            if (width==33) for (std::size_t first=0; first<values.size(); ++first) {
                auto sequential=view.reader<33>(first);
                for (auto i=first; i<values.size(); ++i)
                    if (sequential.next()!=values[i]) throw std::runtime_error("mapped reader differs");
            }
            auto copy=view;
            owner.reset(); view=PackedSuffixArray{};
            if (!std::ranges::equal(copy,values)) throw std::runtime_error("mapped owner lifetime lost");
            const auto reloaded = PackedSuffixArray::fromBytes(width, values.size(),
                std::vector<std::uint8_t>(encoded.begin(), encoded.end()));
            if (!std::ranges::equal(reloaded, values) ||
                reloaded[0] != values[0] ||
                reloaded[values.size()-1] != values.back())
                throw std::runtime_error("packed SA reload differs");
        }
        const std::uint64_t human_physical = 6'200'000'000ULL;
        const std::vector<std::uint64_t> human_values{
            0, 4'294'967'296ULL, human_physical-1, 4'900'000'001ULL};
        const PackedSuffixArray human(human_values, human_physical);
        if (human.bitWidth() != 33 ||
            human.packedBytes().size() != 17 ||
            !std::ranges::equal(human, human_values))
            throw std::runtime_error("human-scale 33-bit positions differ");
        const std::vector<std::uint32_t> legacy{0, 42, 1000};
        if (!std::ranges::equal(PackedSuffixArray(legacy, 1024), legacy))
            throw std::runtime_error("32-bit builder positions differ");
        const PackedSuffixArray wide_domain_from_32_bit_builder(legacy, human_physical);
        if (wide_domain_from_32_bit_builder.bitWidth() != 33 ||
            wide_domain_from_32_bit_builder.packedBytes().size() != 13 ||
            !std::ranges::equal(wide_domain_from_32_bit_builder, legacy))
            throw std::runtime_error("wide domain fell back to 64-bit entries");
        try {
            PackedSuffixArray::fromBytes(31, 2, {});
            throw std::runtime_error("truncated packed SA accepted");
        } catch (const std::invalid_argument&) {}
        if (PackedSuffixArray::fromBytes(3, 1, {0xff})[0] != 7)
            throw std::runtime_error("unused packed padding affected a value");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
