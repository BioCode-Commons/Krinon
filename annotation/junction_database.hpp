#pragma once

#include "service.hpp"

namespace krinon::star2711b {

class GenomeJunctionPreparer final : public IJunctionPreparer {
public:
    Result<PreparedJunctionDatabase> prepare(
        std::span<const JunctionProposal>, const ReferenceView&,
        const AnnotationConfig&) override;
};

namespace star_compat {
// Reserved compatibility declaration. Reference construction uses
// reference/synthetic_junction.hpp.
Result<std::vector<BaseCode>> makeSyntheticSequence(
    const PreparedJunctionDatabase&, const ReferenceView&);
} // namespace star_compat

} // namespace krinon::star2711b
