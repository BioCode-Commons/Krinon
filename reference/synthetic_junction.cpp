#include "synthetic_junction.hpp"

#include <algorithm>

namespace krinon::star2711b {

std::vector<BaseCode> makeSyntheticJunctionSequence(
    std::span<const SjdbEntry> junctions, std::span<const BaseCode> forward,
    std::uint64_t overhang, std::span<const Chromosome> chromosomes) {
    // Keep a fixed stride even at chromosome ends. A seed can never
    // cross padding into the next chromosome or a different junction.
    const auto stride=2*overhang+1;
    std::vector<BaseCode> synthetic(junctions.size()*stride,BaseCode::GenomePadding);
    std::size_t c=0;
    for (const auto& j : junctions) {
        const auto donor=j.donor_sequence_begin.value;
        const auto acceptor=j.acceptor_sequence_begin.value;
        while (c+1<chromosomes.size() && chromosomes[c+1].start.value<=j.lookup_intron.begin.value) ++c;
        const auto stop=chromosomes[c].start.value+chromosomes[c].length;
        const auto left=j.reported_intron.begin.value-donor;
        const auto right=std::min(overhang,stop-acceptor);
        const auto middle=synthetic.begin()+j.id.value*stride+overhang;
        std::copy_n(forward.begin()+donor,left,middle-left);
        std::copy_n(forward.begin()+acceptor,right,middle);
    }
    return synthetic;
}

} // namespace krinon::star2711b
