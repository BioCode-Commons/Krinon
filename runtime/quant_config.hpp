#pragma once

#include "../solo/config.hpp"

namespace krinon::star2711b {

struct QuantOptions {
    bool gene_counts = false;
    SoloOptions solo;
    bool enabled() const { return gene_counts || solo.enabled; }
};

} // namespace krinon::star2711b
