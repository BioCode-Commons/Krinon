#pragma once

#include "../output/sink.hpp"
#include "../sam/attributes.hpp"

namespace krinon::star2711b {

void addSamOptions(std::unique_ptr<IOutputSink>&,const SamAttributes&,ReferenceView,
                   const std::string& prefix,unsigned mates);

} // namespace krinon::star2711b
