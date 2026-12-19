#pragma once

#include "barcode.hpp"

#include <atomic>
#include <optional>

namespace krinon::star2711b::solo {

class ComplexBarcodes {
public:
    explicit ComplexBarcodes(const SoloOptions&);
    Match extract(const BarcodeRead&,BarcodeParts*,bool count=true);
    std::size_t size() const { return size_; }
    unsigned umiLength() const { return length_.load(std::memory_order_relaxed); }
    bool accept(std::uint64_t cell) const { return seen_.empty() || seen_[cell]; }
    std::string label(std::uint64_t cell) const;

private:
    struct Position {
        std::array<int,4> p{};
        Position(std::string_view spec,bool adapter);
        std::optional<std::pair<std::size_t,std::size_t>> range(
            std::size_t read_length,std::size_t start,std::size_t adapter_length) const;
    };
    struct Part {
        Position position;
        std::vector<std::string> labels;
        std::array<std::unordered_map<std::uint64_t,std::uint32_t>,32> index;
        Part(Position,const std::filesystem::path&);
        Match lookup(std::string_view,BarcodeMatch) const;
    };
    std::optional<std::size_t> adapterStart(std::string_view read) const;
    const SoloOptions& opt_;
    Position umi_;
    std::vector<Part> parts_;
    std::size_t size_=1;
    std::atomic<unsigned> length_{0};
    std::vector<unsigned char> seen_;
};

} // namespace krinon::star2711b::solo
