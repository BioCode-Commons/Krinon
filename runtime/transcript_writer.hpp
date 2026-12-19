#pragma once

#include "../output/bam_codec.hpp"
#include "../output/target.hpp"
#include "../quantification/transcript_index.hpp"
#include "../quantification/transcript_options.hpp"

#include <fstream>
#include <mutex>
#include <random>

namespace krinon::star2711b {

class TranscriptWriter {
public:
    TranscriptWriter(const std::filesystem::path&,ReferenceView,std::size_t gene_count,
                     const TranscriptOptions&,const std::string& prefix,unsigned threads);
    void append(std::string&,std::span<const SamRecord>,unsigned worker);
    void submit(std::string_view);
    void finish();
private:
    bool extend(SamRecord&,std::uint64_t& mismatches) const;
    TranscriptIndex index_;
    TranscriptOptions options_;
    const IReferenceSequence* sequence_;
    std::unordered_map<std::string_view,const Chromosome*> chromosomes_;
    ReferenceMetadata targets_;
    BamCodec codec_;
    AlignmentTarget file_;
    std::mutex mutex_;
    std::vector<std::mt19937> rng_;
};

} // namespace krinon::star2711b
