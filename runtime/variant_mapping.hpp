#pragma once

#include "alignment_scheduler.hpp"
#include "../sam/attributes.hpp"

namespace krinon::star2711b {

// Remapping can use a different pipeline (ordinary paired alignment,
// without the optional overlap pass). Its scratch space is created lazily.
FragmentComputer withVariants(const SamAttributes&,const ReferenceMetadata&,WorkspaceFactory&,
                              FragmentComputer,WorkspaceFactory remap_factory={},FragmentComputer remap={});

} // namespace krinon::star2711b
