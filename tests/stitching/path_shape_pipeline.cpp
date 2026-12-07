#include "../../stitching/path_shape.hpp"
#include <iostream>
#include <cstdlib>
namespace {
struct InstalledShapeObservation {
 krinon::star2711b::krinon_stitch::ShapeObserver observer;
 krinon::star2711b::krinon_stitch::ShapeScope scope{observer};
 ~InstalledShapeObservation(){std::uint64_t windows=0;for(const auto& g:observer.totals.groups)windows+=g.windows;if(observer.totals.invalid||!windows){std::cerr<<"observation invariant or missing graph coverage\n";std::abort();}std::cout<<"existing independent oracle with observer active windows="<<windows<<'\n';}
} installed_shape;
}
#include "../pipeline/full_unique.cpp"
