#pragma once

#include "alignment_scheduler.hpp"
#include "../sam/attributes.hpp"

namespace krinon::star2711b {

// A separate remapping pipeline can run ordinary paired alignment. Allocate its scratch space on
// first use.
FragmentComputer withVariants(const SamAttributes&,const ReferenceMetadata&,WorkspaceFactory&,
                              FragmentComputer,WorkspaceFactory remap_factory={},FragmentComputer remap={});

} // namespace krinon::star2711b
