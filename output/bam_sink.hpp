#pragma once

#include "sink.hpp"

namespace krinon::star2711b {
std::unique_ptr<IOutputSink> makeBamSink(OutputFiles, OutputOptions, const ReferenceMetadata&, unsigned);
} // namespace krinon::star2711b
