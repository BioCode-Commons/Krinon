#pragma once

#include "raw.hpp"
#include "clip.hpp"
#include <stdexcept>

#include <algorithm>
#include <string_view>

namespace krinon::star2711b {

inline void convertQuality(std::string& quality,int shift) {
    for (auto& c : quality) c=std::clamp(int(static_cast<unsigned char>(c))+shift,33,126);
}

// Shared by regular-file framing and streaming FASTA/FASTQ. Inputs above
// this layer preserve the original header unless the caller asks to trim it.
inline void prepareRecord(ReadBatch& batch,RawFragment& fragment,std::string_view separators,
                          bool capture,bool barcodes,int quality_shift,const BarcodeInput& input) {
    barcodes=barcodes || input.mate || input.smart;
    if (input.smart) {
        if (batch.barcodes.smart.empty()) batch.barcodes.first=fragment.id.ordinal;
        batch.barcodes.smart.emplace_back().length=fragment.mates[1] ? 1 : 0;
    }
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
            if (input.mate==m+1) {
                if (fragment.format!=FastxFormat::Fastq)
                    throw std::runtime_error("embedded barcode input requires FASTQ");
                batch.barcodes.reads.push_back({raw.sequence.substr(0,input.length),quality.substr(0,input.length)});
            }
            // Barcode quality uses raw positions. RNA quality covers only mapped input.
            const auto clip=input.clipping ? input.clipping->mates[m].trim(raw.sequence) : ClipState{};
            const auto bases=raw.sequence.size()-clip.total_5p-clip.total_3p;
            if (input.smart) {
                auto& smart=batch.barcodes.smart.back();
                smart.length+=bases;
                smart.trim5[m]=clip.total_5p;
                smart.trim3[m]=clip.total_3p;
            }
            batch.barcodes.rna_bases+=bases;
            batch.barcodes.rna_q30+=fragment.format==FastxFormat::Fasta ? bases :
                std::count_if(quality.begin()+clip.total_5p,quality.end()-clip.total_3p,
                              [cut=input.quality_base+30](unsigned char q){return q>=cut;});
        }
    }
}

} // namespace krinon::star2711b
