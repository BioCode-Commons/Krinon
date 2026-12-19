#pragma once

#include "config.hpp"
#include "../common/barcode.hpp"

#include <array>
#include <span>
#include <unordered_map>

namespace krinon::star2711b::solo {

enum BarcodeStatus { NoAdapter, NoUmi, NoCb, Ncb, Numi, Homopolymer, NoMatch,
                     TooManyMismatch, TooManyMatches, Exact, Single, Multiple, StatusCount };
struct Match {
    std::uint64_t cell=0;
    std::uint32_t umi=0;
    BarcodeStatus status=NoMatch;
    std::uint32_t q30=0,matches=0;
};

class Barcodes {
public:
    explicit Barcodes(const SoloOptions&);
    Match extract(const BarcodeRead&);
    bool accept(std::uint64_t cell) const;
    std::uint64_t resolve(std::string_view cb,std::string_view quality) const;
    bool known() const { return opt_.smart || !list_.empty(); }
    std::size_t size() const { return opt_.smart ? opt_.group_names.size() : list_.size(); }
    std::string label(std::uint64_t cell) const;
private:
    Match match(std::string_view cb,std::string_view quality,bool final) const;
    const SoloOptions& opt_;
    std::vector<std::uint64_t> list_;
    std::unordered_map<std::uint64_t,std::uint32_t> lookup_;
    std::vector<std::uint64_t> counts_;
    bool pseudo_;
};

} // namespace krinon::star2711b::solo
