#include "quant_sink.hpp"
#include "../solo/processor.hpp"
#include "../quantification/gene_counts.hpp"

namespace krinon::star2711b {
namespace {

// Count before serialization, while both mates and every alignment are
// available. A memoized fragment still contributes on each occurrence.
class QuantSink final : public IOutputSink {
public:
    QuantSink(std::unique_ptr<IOutputSink> sink, const ReferenceMetadata& reference,
              const std::filesystem::path& annotation, std::string prefix,
              const QuantOptions& config, unsigned threads)
        : sink_(std::move(sink)),
          genes_(annotation,reference,config.gene_counts ? GeneIndex::Mode::Exons :
                 config.solo.full ? GeneIndex::Mode::GeneSpans : GeneIndex::Mode::Names),
          prefix_(std::move(prefix)) {
        if (config.gene_counts) counts_.emplace(genes_);
        if (config.solo.enabled) {
            if (config.solo.full && config.gene_counts) full_.emplace(annotation,reference,GeneIndex::Mode::GeneSpans);
            solo_.emplace(config.solo,annotation,reference,full_ ? *full_ : genes_,threads);
        }
    }

    bool concurrentWrites() const noexcept override { return sink_->concurrentWrites(); }
    Status begin(std::span<const std::byte> header) override { return sink_->begin(header); }
    Status append(OutputBatch& batch, FragmentId id, ProjectedOutput& projected) override {
        if (counts_) counts_->add(projected.records);
        if (solo_) solo_->add(batch.barcodes.reads.at(id.ordinal-batch.barcodes.first),projected.records);
        return sink_->append(batch,id,projected);
    }
    Status submit(OutputBatch&& batch) override {
        if (solo_) {
            solo_->addQuality(batch.barcodes);
            batch.barcodes={};
        }
        return sink_->submit(std::move(batch));
    }
    Status finish(std::span<const std::byte> junctions,const WorkerStatistics& stats) override {
        if (counts_) counts_->write(prefix_+"ReadsPerGene.out.tab",stats.totals);
        if (solo_) {
            solo_->write(prefix_,stats.totals);
            solo_.reset();
        }
        return sink_->finish(junctions,stats);
    }
    void stopWaiting() noexcept override { sink_->stopWaiting(); }
    void cancel() noexcept override { sink_->cancel(); }
private:
    std::unique_ptr<IOutputSink> sink_;
    GeneIndex genes_;
    std::optional<GeneCounts> counts_;
    std::optional<GeneIndex> full_;
    std::optional<solo::Processor> solo_;
    std::string prefix_;
};

} // namespace

std::unique_ptr<IOutputSink> attachQuantification(std::unique_ptr<IOutputSink> sink,
        const QuantOptions& config,const ReferenceMetadata& reference,
        const std::filesystem::path& annotation,const std::string& prefix,unsigned threads) {
    if (!config.enabled()) return sink;
    return std::make_unique<QuantSink>(std::move(sink),reference,annotation,prefix,config,threads);
}

} // namespace krinon::star2711b
