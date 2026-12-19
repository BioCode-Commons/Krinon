#pragma once

#include "raw.hpp"

#include <algorithm>
#include <string_view>

namespace krinon::star2711b {

inline void convertQuality(std::string& quality,int shift) {
    for (auto& c : quality) c=std::clamp(int(static_cast<unsigned char>(c))+shift,33,126);
}

// Shared by regular-file framing and streaming FASTA/FASTQ. Inputs above
// this layer preserve the original header unless the caller asks to trim it.
inline void prepareRecord(ReadBatch& batch,RawFragment& fragment,std::string_view separators,
                          bool capture,bool barcodes,int quality_shift) {
    auto& name=fragment.mates[0]->header;
    if (!separators.empty()) {
        const auto cut=separators.size()==1 ? name.find(separators.front(),1) : name.find_first_of(separators,1);
        if (cut!=name.npos) {
            const auto stop=name.find_first_of(" \t");
            if (cut<stop) name.erase(cut,stop-cut);
        }
    }
    if (!capture && !barcodes && !quality_shift) return;
    for (unsigned m=0;m<(fragment.mates[1] ? 2u : 1u);++m) {
        auto& raw=*fragment.mates[m];
        auto& quality=*raw.quality;
        if (quality_shift && fragment.format==FastxFormat::Fastq)
            convertQuality(quality,quality_shift);
        if (capture) batch.originals.reads[fragment.id.ordinal-batch.originals.first][m]={raw.header,raw.sequence,quality};
        if (barcodes) {
            batch.barcodes.rna_bases+=raw.sequence.size();
            if (fragment.format==FastxFormat::Fasta) {
                batch.barcodes.rna_q30+=raw.sequence.size();
                continue;
            }
            batch.barcodes.rna_q30+=std::count_if(quality.begin(),quality.end(),[](unsigned char q){return q>=63;});
        }
    }
}

} // namespace krinon::star2711b
