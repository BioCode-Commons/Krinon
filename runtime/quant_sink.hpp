#pragma once

#include "../output/sink.hpp"
#include "quant_config.hpp"
#include "../reads/input_config.hpp"

#include <algorithm>
#include <stdexcept>

namespace krinon::star2711b {

std::unique_ptr<IOutputSink> attachQuantification(std::unique_ptr<IOutputSink>,
    const QuantOptions&, ReferenceView, const std::filesystem::path& annotation,
    const std::string& prefix, unsigned threads);

inline void addBarcodeInputs(InputSpec& input, const SoloOptions& solo, const ReadOptions& reads) {
    input.limits=reads.limits;
    input.alignment=reads.alignment;
    if (!solo.enabled) {
        input.alignment.sequence.clear();
        input.alignment.quality.clear();
        return;
    }
    input.barcode.clipping=reads.clipping;
    input.barcode.smart=solo.smart;
    input.barcode.quality_base=solo.quality_base;
    input.barcode.string_labels=solo.string_labels;
    input.barcode.umi_length=solo.umi_len;
    if (solo.smart || input.alignment.enabled) return;
    if (solo.barcode_mate) {
        input.barcode.mate=solo.barcode_mate;
        input.barcode.length=std::max(solo.cb_start+solo.cb_len,solo.umi_start+solo.umi_len)-1;
        for (const auto& tag : solo.raw_tags)
            if (tag=="sS" || tag=="sQ") input.barcode.length=std::string::npos;
        return;
    }
    if (solo.files.size()!=input.groups.size())
        throw std::invalid_argument("one barcode FASTQ required per input group");
    for (std::size_t i=0; i<input.groups.size(); ++i) input.groups[i].barcode=solo.files[i];
}

template<class Options>
void addQuantification(std::unique_ptr<IOutputSink>& sink, const Options& options,
                       ReferenceView reference) {
    if (!options.quant.enabled()) return;
    const auto prefix=options.outFileNamePrefix.value_or(options.output_sam.string()+".");
    const auto annotation=options.align.original ? options.genome_dir/"OriginalGenome" :
        options.junctions.annotation.sjdbGTFfile ?
        std::filesystem::path(prefix+"_STARgenome") : options.genome_dir;
    sink=attachQuantification(std::move(sink),options.quant,reference,annotation,prefix,options.threads);
}

} // namespace krinon::star2711b
