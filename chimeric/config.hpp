#pragma once

#include <cstdint>

namespace krinon::star2711b::chimeric {

struct Config {
    unsigned minimum=0,overhang=20,read_gap=0,main_limit=10;
    int score_min=0,drop=20,separation=10,noncanonical=-1;
    unsigned multiple=0,range=1,nonchim_drop=20;
    bool ban_n=true,summary=false,solo=false;
    bool junctions=true,separate=false,within=false,hard_clip=true,outer_template=false;
    std::uint64_t intron_max=0,mate_gap_max=0;
};

} // namespace krinon::star2711b::chimeric
