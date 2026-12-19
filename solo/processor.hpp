#pragma once

#include "config.hpp"
#include "../common/barcode.hpp"
#include "../quantification/gene_counts.hpp"

#include <memory>

namespace krinon::star2711b::solo {

class Processor {
public:
    Processor(const SoloOptions&,const std::filesystem::path&,const ReferenceMetadata&,
              const GeneIndex&,unsigned threads);
    ~Processor();
    void add(const BarcodeBatch&,ProjectedOutput&,FragmentId);
    void barcodeOnly(const BarcodeBatch&,ProjectedOutput&,std::uint64_t ordinal);
    void appendCorrected(std::uint64_t ordinal,std::string& bytes) const;
    void addQuality(const BarcodeBatch&);
    void write(const std::string& prefix,const StatsDelta&,std::span<const std::byte> table);
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace krinon::star2711b::solo
