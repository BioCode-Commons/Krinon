#include "quant_sink.hpp"
#include "transcript_writer.hpp"
#include "../solo/processor.hpp"
#include "../solo/cells.hpp"
#include "../quantification/gene_counts.hpp"

namespace krinon::star2711b {
void runCellFiltering(const std::filesystem::path& input,const std::string& prefix,const SoloOptions& opt) {
    solo::filterMatrix(input,prefix,opt);
}

namespace {

// Count before serialization, while both mates and every alignment are
// available. A memoized fragment still contributes on each occurrence.
class QuantSink final : public IOutputSink {
public:
    QuantSink(std::unique_ptr<IOutputSink> sink, ReferenceView view,
              const std::filesystem::path& annotation, std::string prefix,
              const QuantOptions& config, unsigned threads)
        : sink_(std::move(sink)),
          genes_(config.solo.features.empty() && !config.gene_counts && !config.transcripts.write() ? GeneIndex{} :
                 GeneIndex(annotation,*view.metadata,config.gene_counts ? GeneIndex::Mode::Exons :
                 config.solo.needsSpans() ? GeneIndex::Mode::GeneSpans : GeneIndex::Mode::Names)), corrected_(config.solo.corrected),
          prefix_(std::move(prefix)) {
        if (config.gene_counts) counts_.emplace(genes_);
        if (config.transcripts.write())
            transcripts_.emplace(annotation,view,genes_.genes().size(),config.transcripts,prefix_,threads);
        if (config.solo.enabled) {
            if (config.solo.needsSpans() && config.gene_counts) full_.emplace(annotation,*view.metadata,GeneIndex::Mode::GeneSpans);
            solo_.emplace(config.solo,annotation,*view.metadata,full_ ? *full_ : genes_,threads);
        }
    }

    bool concurrentWrites() const noexcept override { return sink_->concurrentWrites(); }
    Status begin(std::span<const std::byte> header) override { return sink_->begin(header); }
    Status append(OutputBatch& batch, FragmentId id, ProjectedOutput& projected) override {
        if (projected.disposition.chimeric) {
            if (projected.barcode_writer && solo_) solo_->barcodeOnly(batch.barcodes,projected,id.ordinal);
            return sink_->append(batch,id,projected);
        }
        if (counts_) counts_->add(projected.records);
        if (transcripts_) transcripts_->append(batch.transcript_data,projected.records,batch.worker);
        if (solo_) solo_->add(batch.barcodes,projected,{batch.file_group,id.ordinal});
        return sink_->append(batch,id,projected);
    }
    Status submit(OutputBatch&& batch) override {
        if (transcripts_) transcripts_->submit(batch.transcript_data);
        if (solo_) {
            solo_->addQuality(batch.barcodes);
            batch.barcodes={};
        }
        return sink_->submit(std::move(batch));
    }
    Status finish(std::span<const std::byte> junctions,const WorkerStatistics& stats) override {
        if (transcripts_) { transcripts_->finish(); transcripts_.reset(); }
        if (counts_) counts_->write(prefix_+"ReadsPerGene.out.tab",stats.totals);
        if (solo_) {
            solo_->write(prefix_,stats.totals,junctions);
            if (corrected_) sink_->setSortedTags([this](std::uint64_t ordinal,std::string& bytes) {
                solo_->appendCorrected(ordinal,bytes);
            });
            else solo_.reset();
        }
        return sink_->finish(junctions,stats);
    }
    void stopWaiting() noexcept override { sink_->stopWaiting(); }
    void cancel() noexcept override { sink_->cancel(); }
private:
    std::unique_ptr<IOutputSink> sink_;
    GeneIndex genes_;
    bool corrected_;
    std::optional<GeneCounts> counts_;
    std::optional<GeneIndex> full_;
    std::optional<solo::Processor> solo_;
    std::optional<TranscriptWriter> transcripts_;
    std::string prefix_;
};

} // namespace

std::unique_ptr<IOutputSink> attachQuantification(std::unique_ptr<IOutputSink> sink,
        const QuantOptions& config,ReferenceView view,
        const std::filesystem::path& annotation,const std::string& prefix,unsigned threads) {
    if (!config.enabled()) return sink;
    return std::make_unique<QuantSink>(std::move(sink),view,annotation,prefix,config,threads);
}

} // namespace krinon::star2711b
