#pragma once

#include "model.hpp"
#include "config.hpp"
#include "../reference/view.hpp"

namespace krinon::star2711b {

struct EncodedFragment {
    FragmentId fragment;
    std::vector<std::byte> sam;
    std::array<std::vector<std::byte>, 2> unmapped_fastx;
};
void appendSamRecords(std::string&, const ProjectedOutput&);
Result<EncodedFragment> encodeSam(const FragmentId&, const ProjectedOutput&);
Result<std::vector<std::byte>> encodeSamHeader(const ReferenceMetadata&,
    const SamConfig&, const BaselineIdentity&);

} // namespace krinon::star2711b
