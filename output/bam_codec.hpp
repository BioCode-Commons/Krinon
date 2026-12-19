#pragma once

#include "../sam/model.hpp"
#include "../reference/view.hpp"

#include <string_view>
#include <unordered_map>

namespace krinon::star2711b {

class BamCodec {
public:
    explicit BamCodec(const ReferenceMetadata&);
    std::string header(std::string_view sam_header, bool coordinate) const;
    // Append one binary record, returning its unsigned (reference,position) key.
    std::uint64_t append(std::string&, const SamRecord&, bool no_quality) const;
private:
    const ReferenceMetadata& reference_;
    std::unordered_map<std::string_view, std::int32_t> names_;
};

} // namespace krinon::star2711b
