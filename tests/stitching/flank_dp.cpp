#define main original_krinon_dp_main
#include "krinon_dp.cpp"
#undef main
#include "../../stitching/flank_observer.hpp"
int main(){auto observer=std::make_unique<krinon_stitch::FlankObserver>();int result;{krinon_stitch::FlankScope scope(*observer);result=original_krinon_dp_main();}if(observer->in_window||krinon_stitch::activeFlank()||observer->totals.invalid)return 1;observer->totals.write(std::cout);std::cout<<"\noriginal complete DP under observer passed\n";return result;}
