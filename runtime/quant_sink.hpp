#pragma once

#include "../output/sink.hpp"
#include "quant_config.hpp"
#include "../reads/input_config.hpp"

#include <stdexcept>

namespace krinon::star2711b {

std::unique_ptr<IOutputSink> attachQuantification(std::unique_ptr<IOutputSink>,
    const QuantOptions&, const ReferenceMetadata&, const std::filesystem::path& annotation,
    const std::string& prefix, unsigned threads);

inline void addBarcodeInputs(InputSpec& input, const SoloOptions& solo) {
    if (!solo.enabled) return;
    if (solo.files.size()!=input.groups.size())
        throw std::invalid_argument("one barcode FASTQ required per input group");
    for (std::size_t i=0; i<input.groups.size(); ++i) input.groups[i].barcode=solo.files[i];
}

template<class Options>
void addQuantification(std::unique_ptr<IOutputSink>& sink, const Options& options,
                       const ReferenceMetadata& reference) {
    if (!options.quant.enabled()) return;
    const auto prefix=options.outFileNamePrefix.value_or(options.output_sam.string()+".");
    const auto annotation=options.junctions.annotation.sjdbGTFfile ?
        std::filesystem::path(prefix+"_STARgenome") : options.genome_dir;
    sink=attachQuantification(std::move(sink),options.quant,reference,annotation,prefix,options.threads);
}

} // namespace krinon::star2711b
