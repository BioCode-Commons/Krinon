#include "../common/directories.hpp"
#include "processor.hpp"
#include "junctions.hpp"
#include "partition.hpp"
#include "read_tags.hpp"
#include "velocity.hpp"
#include "transcript_3p.hpp"
#include "smartseq.hpp"
#include "cell_stats.hpp"
#include "multimappers.hpp"
#include "../quantification/transcript_index.hpp"

#include <algorithm>
#include <atomic>
#include <exception>
#include <optional>
#include <stdexcept>
#include <thread>

namespace krinon::star2711b::solo {
namespace {

template <std::size_t N> struct StoredHit {
    std::uint64_t cell;
    std::uint32_t umi;
    std::array<int, N> gene;
    std::uint32_t ordinal;
};
struct Hit : StoredHit<featureNames.size()> {
    std::uint32_t velocity_model = 0;
};

} // namespace

struct Processor::Impl {
    SoloOptions options;
    Barcodes barcodes;
    ReadTags tags;
    const GeneIndex& genes;
    std::unique_ptr<TranscriptIndex> transcripts;
    unsigned threads;
    BarcodeStats stats{};
    QualityStats quality{};
    std::array<FeatureStats, featureNames.size()> feature{};
    // Preserve the smaller on-disk record for one or two requested features.
    std::array<Partition<StoredHit<2>>, partitionCount> compact;
    std::array<Partition<Hit>, partitionCount> extended;
    bool useCompactHits() const { return !velocity && options.features.size() <= 2; }
    std::unique_ptr<Velocity> velocity;
    std::unique_ptr<Transcript3p> end_counts;
    std::unique_ptr<SmartSeq> smart;
    std::unique_ptr<MultiGenes> multiple;
    struct UnresolvedHit : Pending<Hit> {
        ReadFlags flags;
    };
    struct SingleMatch {
        std::uint64_t cell;
        ReadFlags flags;
    };
    Partition<UnresolvedHit> unresolved;
    Partition<SingleMatch> delayed_stats;
    std::unique_ptr<CellStats> cell_stats;
    std::unique_ptr<JunctionCounter> junctions;
    using FeatureColumns = std::array<std::vector<Column>, featureNames.size()>;
    struct WorkerColumns {
        FeatureColumns features;
        std::vector<VelocityColumn> velocity;
        std::vector<Column> junctions;
        std::exception_ptr failure;
    };

    Impl(const SoloOptions& opt, const std::filesystem::path& dir, const ReferenceMetadata& ref,
         const GeneIndex& index, unsigned n)
        : options(opt), barcodes(options), genes(index), threads(std::clamp(n, 1u, 8u)) {
        if (!opt.distributions.empty()) multiple = std::make_unique<MultiGenes>();
        if (opt.read_stats && !opt.features.empty() && !opt.tag_only)
            cell_stats = std::make_unique<CellStats>(options);
        if (opt.smart) smart = std::make_unique<SmartSeq>();
        if (opt.transcript3p && !opt.clusters.empty())
            end_counts = std::make_unique<Transcript3p>(opt.clusters, barcodes);
        if (opt.velocity) velocity = std::make_unique<Velocity>();
        if (opt.junctions) junctions = std::make_unique<JunctionCounter>(ref);
        if (opt.has(GeneFeature::Gene) || opt.has(GeneFeature::ExonFirst) || opt.has(GeneFeature::Ex50pAS))
            transcripts = std::make_unique<TranscriptIndex>(dir, ref, index.genes().size());
    }

    void store(const Hit& h) {
        const auto key = partitionIndex(h.cell & ~requires_exact);
        if (useCompactHits())
            compact[key].push({h.cell, h.umi, {h.gene[0], h.gene[1]}, h.ordinal});
        else
            extended[key].push(h);
    }
    void rejected(const auto& h, FeatureStatus status) {
        for (std::size_t i = 0; i < options.features.size(); ++i)
            if (h.gene[i] >= 0 || h.gene[i] < GeneAssignment::ambiguous) increment(feature[i][status]);
    }
    int assignment(GeneFeature mode, std::span<const SamRecord> records, std::optional<int>& exonic,
                   unsigned* priority = nullptr) const {
        if (mode == GeneFeature::Full) return genes.assign(records).gene[options.strand];
        if (mode == GeneFeature::Ex50pAS)
            return transcripts->exonPriority(records, options.strand, nullptr, priority);
        if (!exonic) exonic = transcripts->assign(records).gene[options.strand];
        if (mode == GeneFeature::ExonFirst && *exonic == GeneAssignment::missing)
            return genes.containing(records).gene[options.strand];
        return *exonic;
    }
    // Keep the usual single-ID lookup allocation free. A second pass is
    // needed only for an ambiguous feature when its weights were requested.
    int candidates(GeneFeature mode, std::span<const SamRecord> records, int exonic) {
        GeneCandidates list{options.strand};
        if (mode == GeneFeature::Full)
            genes.assign(records, &list);
        else if (mode == GeneFeature::Ex50pAS)
            transcripts->exonPriority(records, options.strand, &list);
        else if (mode == GeneFeature::ExonFirst && exonic == GeneAssignment::missing)
            genes.containing(records, &list);
        else
            transcripts->scan(records, nullptr, &list);
        return multiple->intern(std::move(list.ids));
    }
    void geneTags(std::span<SamRecord> records, int gene, bool multi) const {
        for (std::size_t i = 0, j = 0; i < records.size(); i = j) {
            while (j < records.size() && records[j].alignment_ordinal == records[i].alignment_ordinal)
                ++j;
            auto hit = records.subspan(i, j - i);
            std::optional<int> exonic;
            const bool unique =
                gene >= 0 && (!multi || assignment(options.features.front(), hit, exonic) == gene);
            for (auto& r : hit)
                if (!(r.flag & 4)) {
                    r.tags.push_back({{'G', 'X'}, 'Z', unique ? genes.genes()[gene].id : "-"});
                    r.tags.push_back({{'G', 'N'}, 'Z', unique ? genes.genes()[gene].name : "-"});
                }
        }
    }
    void addSmart(const SmartRead& read, std::span<const SamRecord> records, std::uint32_t cell,
                  bool projected) {
        increment(stats[Exact]);
        bool mapped = false, multi = false;
        for (const auto& r : records)
            if (!(r.flag & 4)) {
                mapped = true;
                multi |= r.alignment_ordinal != 0;
            }
        ReadFlags flags{};
        if (cell_stats) flags = cell_stats->begin(records, mapped, multi, Exact);
        const auto span = mapped && !multi ? extendedSpan(records, read, projected) : 0;
        if (junctions) junctions->add(options, {cell, 0, Exact}, {}, records, mapped, multi, span);
        std::optional<int> exonic;
        for (std::size_t i = 0; i < options.features.size(); ++i) {
            auto& counts = feature[i];
            if (!mapped) {
                increment(counts[Unmapped]);
                continue;
            }
            const auto mode = options.features[i];
            unsigned priority = 6;
            const auto gene = assignment(mode, records, exonic, cell_stats ? &priority : nullptr);
            if (cell_stats)
                cell_stats->annotate(flags, i, gene, exonic && *exonic != GeneAssignment::missing,
                                     priority);
            if (gene == GeneAssignment::missing) {
                increment(counts[Missing]);
                continue;
            }
            if (gene == GeneAssignment::ambiguous) {
                increment(counts[Ambiguous]);
                if (multi) increment(counts[AmbiguousMulti]);
                continue;
            }
            auto key = span;
            // For multiple loci assigned to a single gene STAR deduplicates
            // on the last alignment supporting that gene.
            if (multi && (options.dedup != UmiDedup::None || options.dedup_modes.size() > 1)) {
                for (std::size_t end = records.size(); end;) {
                    auto begin = end - 1;
                    while (begin &&
                           records[begin - 1].alignment_ordinal == records[begin].alignment_ordinal)
                        --begin;
                    auto hit = records.subspan(begin, end - begin);
                    std::optional<int> match;
                    if (assignment(mode, hit, match) == gene) {
                        key = extendedSpan(hit, read, projected);
                        break;
                    }
                    end = begin;
                }
            }
            increment(counts[ExactMatch]);
            smart->add(i, {key, cell, std::uint32_t(gene)});
        }
        if (cell_stats) cell_stats->add(cell, flags);
    }
    void add(const BarcodeRead& read, std::span<SamRecord> records, std::uint64_t ordinal,
             bool projected_pair, const BarcodeWriter* write) {
        std::optional<BarcodeParts> parts;
        if (options.complex) {
            increment(quality.barcode_bases, read.quality.size());
        }
        if (write || ((options.complex || options.string_labels) && !options.raw_tags.empty()))
            parts.emplace();
        auto m = barcodes.extract(read, parts ? &*parts : nullptr);
        if (write) (*write)(parts->cb, parts->umi);
        increment(quality.barcode_q30, m.q30);
        if (barcodes.known()) increment(stats[m.status]);
        if (!options.raw_tags.empty())
            appendBarcodeTags(options, barcodes, read, m, records, parts ? &*parts : nullptr);
        if (options.tag_only || (m.status < Exact && !options.gene_tags && !cell_stats)) return;
        if (options.corrected && ordinal > UINT32_MAX)
            throw std::length_error("corrected BAM tags support up to 2^32 fragments");
        bool mapped = false, multi = false;
        for (const auto& r : records)
            if (!(r.flag & 4)) {
                mapped = true;
                multi |= r.alignment_ordinal != 0;
            }
        if (junctions && m.status >= Exact) junctions->add(options, m, read, records, mapped, multi);
        if (options.features.empty()) return;
        Hit h{{m.cell, m.umi, {}, std::uint32_t(ordinal)}};
        h.gene.fill(GeneAssignment::missing);
        std::optional<int> exonic;
        if (end_counts && mapped && m.status >= Exact)
            exonic = end_counts->observe(*transcripts, m, ordinal, records, options.strand);
        ReadFlags flags{};
        if (cell_stats) flags = cell_stats->begin(records, mapped, multi, m.status);
        bool assigned = false;
        for (std::size_t i = 0; i < options.features.size(); ++i) {
            auto& counts = feature[i];
            if (!mapped) {
                if (m.status >= Exact) increment(counts[Unmapped]);
                continue;
            }
            unsigned priority = 6;
            const auto g = h.gene[i] =
                assignment(options.features[i], records, exonic, cell_stats ? &priority : nullptr);
            if (cell_stats)
                cell_stats->annotate(flags, i, g, exonic && *exonic != GeneAssignment::missing, priority);
            assigned |= g >= 0;
            if (i == 0 && options.gene_tags) geneTags(records, g, multi);
            if (m.status < Exact) continue;
            if (g == GeneAssignment::missing)
                increment(counts[Missing]);
            else if (g == GeneAssignment::ambiguous) {
                increment(counts[Ambiguous]);
                if (multi) increment(counts[AmbiguousMulti]);
                if (multiple) {
                    h.gene[i] =
                        candidates(options.features[i], records, exonic.value_or(GeneAssignment::missing));
                    assigned = true;
                    if (m.status == Exact) increment(counts[ExactMatch]);
                }
            } else if (m.status == Exact)
                increment(counts[ExactMatch]);
        }
        if (cell_stats) {
            if (m.status == Exact)
                cell_stats->add(m.cell, flags);
            else if (m.status == Single)
                delayed_stats.push({m.cell, flags});
            else if (m.status < Exact && barcodes.known())
                cell_stats->add(UINT64_MAX, flags);
        }
        if (m.status < Exact) return;
        if (velocity && mapped && !multi)
            h.velocity_model = velocity->classify(*transcripts, records, options.strand, projected_pair);
        if (!options.corrected && !assigned && !h.velocity_model && !(cell_stats && m.status == Multiple))
            return;
        if (m.status == Multiple) {
            unresolved.push({{h, read, options}, flags});
        } else {
            if (m.status == Single) h.cell |= requires_exact;
            store(h);
        }
    }
    // All observations for one cell share a partition. Collapse molecules
    // independently per feature, then apply the same UMI corrections to
    // sorted BAM tags and to the velocity classification for this cell.
    void countCells(auto& partition, WorkerColumns& columns) {
        auto hits = partition.take();
        std::erase_if(hits, [&](auto& h) {
            if (!(h.cell & requires_exact)) return false;
            h.cell &= ~requires_exact;
            if (barcodes.accept(h.cell)) return false;
            rejected(h, Unsupported);
            return true;
        });
        std::sort(hits.begin(), hits.end(), [](const auto& a, const auto& b) { return a.cell < b.cell; });
        std::vector<Molecule> molecules;
        std::vector<MultiRead> ambiguous;
        std::vector<std::uint32_t> excluded;
        UmiCorrections changes;
        std::vector<VelocityRead> velocity_reads;
        for (std::size_t begin = 0, end = 0; begin < hits.size(); begin = end) {
            const auto cell = hits[begin].cell;
            while (end < hits.size() && hits[end].cell == cell)
                ++end;
            for (std::size_t i = 0; i < options.features.size(); ++i) {
                molecules.clear();
                ambiguous.clear();
                excluded.clear();
                for (auto j = begin; j < end; ++j) {
                    const auto g = hits[j].gene[i];
                    if (g >= 0)
                        molecules.push_back({std::uint32_t(g), hits[j].umi, 1});
                    else if (g < GeneAssignment::ambiguous)
                        ambiguous.push_back({hits[j].umi, g});
                }
                const bool correct_tags = options.corrected && i == 0;
                const bool classify = velocity && options.features[i] == GeneFeature::Gene;
                const bool record = correct_tags || classify;
                if (record) changes.clear();
                if (!molecules.empty() || !ambiguous.empty()) {
                    auto& col = columns.features[i].emplace_back(
                        countMolecules(cell, molecules, options, record ? &changes : nullptr,
                                       ambiguous.empty() ? nullptr : &excluded));
                    if (!ambiguous.empty()) multiple->distribute(col, ambiguous, excluded, options);
                }
                if (!record) continue;
                velocity_reads.clear();
                for (auto j = begin; j < end; ++j) {
                    const auto& h = hits[j];
                    const auto g = h.gene[i];
                    auto umi = h.umi;
                    if (g >= 0) {
                        const auto key = (std::uint64_t(g) << 32) | umi;
                        if (auto it = changes.find(key); it != changes.end()) umi = it->second;
                        if (options.filtering == UmiFilter::CellRanger) {
                            const auto wanted = std::pair{std::uint32_t(g), umi};
                            auto it = std::lower_bound(
                                molecules.begin(), molecules.end(), wanted,
                                [](auto m, auto p) { return std::pair{m.gene, m.umi} < p; });
                            if (it == molecules.end() || it->gene != wanted.first || it->umi != umi)
                                umi = UINT32_MAX;
                        }
                    }
                    if (correct_tags) tags.set(h.ordinal, cell, umi);
                    if constexpr (requires { h.velocity_model; })
                        if (classify && h.velocity_model) velocity_reads.push_back({umi, h.velocity_model});
                }
                if (!velocity_reads.empty())
                    columns.velocity.push_back(velocity->collapse(cell, velocity_reads, *transcripts));
            }
        }
    }
    // Barcode support is only known after input ends. Resolve ambiguous
    // hits before any worker takes ownership of the destination partition.
    void resolveBarcodes() {
        if (cell_stats)
            delayed_stats.drain([&](const auto& part) {
                for (const auto& p : part)
                    cell_stats->add(barcodes.accept(p.cell) ? p.cell : UINT64_MAX, p.flags);
            });
        unresolved.drain([&](auto& part) {
            for (auto& p : part) {
                p.hit.cell = p.resolve(barcodes, options.cb_len);
                if (cell_stats) cell_stats->add(p.hit.cell, p.flags);
                if (p.hit.cell == UINT64_MAX)
                    rejected(p.hit, Unresolved);
                else
                    store(p.hit);
            }
        });
    }

    void countPartition(std::size_t partition, WorkerColumns& columns) {
        if (junctions) junctions->count(partition, barcodes, options, columns.junctions);
        if (smart) {
            for (std::size_t i = 0; i < options.features.size(); ++i)
                smart->count(i, partition, options, columns.features[i]);
        } else if (!options.features.empty()) {
            if (useCompactHits())
                countCells(compact[partition], columns);
            else
                countCells(extended[partition], columns);
        }
    }

    void countPartitions(std::vector<WorkerColumns>& workers) {
        std::atomic<std::size_t> next{};
        std::vector<std::jthread> pool;
        for (unsigned t = 0; t < threads; ++t) {
            pool.emplace_back([&, t] {
                try {
                    for (;;) {
                        const auto partition = next.fetch_add(1);
                        if (partition >= partitionCount) break;
                        countPartition(partition, workers[t]);
                    }
                } catch (...) {
                    workers[t].failure = std::current_exception();
                    next.store(partitionCount);
                }
            });
        }
        for (auto& thread : pool)
            thread.join();
        for (const auto& worker : workers)
            if (worker.failure) std::rethrow_exception(worker.failure);
    }

    // Reuse the first worker's vectors. Merge one feature at a time so a
    // matrix can be written before allocating space for the next one.
    void writeMatrices(const std::filesystem::path& dir, const StatsDelta& totals,
                       std::vector<WorkerColumns>& workers) {
        auto& merged = workers.front();
        if (junctions) {
            for (unsigned t = 1; t < threads; ++t)
                for (auto& col : workers[t].junctions)
                    merged.junctions.push_back(std::move(col));
            writeFeature(dir / "SJ", "SJ", options, barcodes, junctions->rows(), merged.junctions,
                         junctions->stats, stats, quality, totals);
        }
        std::vector<std::uint64_t> selected_cells;
        for (std::size_t i = 0; i < options.features.size(); ++i) {
            const auto name = featureNames[static_cast<unsigned>(options.features[i])];
            auto& columns = merged.features[i];
            for (unsigned t = 1; t < threads; ++t)
                for (auto& col : workers[t].features[i])
                    columns.push_back(std::move(col));
            const bool save = velocity && options.features[i] == GeneFeature::Gene;
            writeFeature(dir / name, name, options, barcodes, {genes.genes()}, columns, feature[i], stats,
                         quality, totals, save ? &selected_cells : nullptr);
            if (cell_stats) cell_stats->write(dir / name, i, barcodes, columns);
        }
        if (velocity) {
            for (unsigned t = 1; t < threads; ++t)
                for (auto& col : workers[t].velocity)
                    merged.velocity.push_back(std::move(col));
            writeVelocity(dir / "Velocyto", options, barcodes, genes.genes(), merged.velocity,
                          selected_cells, stats, quality, totals);
        }
    }

    void write(const std::string& prefix, const StatsDelta& totals, std::span<const std::byte> table) {
        const std::filesystem::path dir(prefix + options.names[0]);
        krinon::star2711b::createRunDirectories(dir);
        writeBarcodeStats(dir / "Barcodes.stats", stats);
        if (options.tag_only) return;
        options.umi_len = barcodes.umiLength();
        if (end_counts) end_counts->write(dir / "Transcript3p", options, *transcripts, genes);
        if (junctions) junctions->prepare(table, barcodes, options);
        if (options.corrected) tags.resize(totals.reads);
        resolveBarcodes();
        std::vector<WorkerColumns> workers(threads);
        countPartitions(workers);
        writeMatrices(dir, totals, workers);
    }
};

Processor::Processor(const SoloOptions& opt, const std::filesystem::path& dir, const ReferenceMetadata& ref,
                     const GeneIndex& genes, unsigned threads)
    : impl_(std::make_unique<Impl>(opt, dir, ref, genes, threads)) {
}
Processor::~Processor() = default;
void Processor::add(const BarcodeBatch& batch, ProjectedOutput& output, FragmentId id) {
    const auto offset = id.ordinal - batch.first;
    if (impl_->smart) {
        if (output.barcode_writer) (*output.barcode_writer)({}, {});
        impl_->addSmart(batch.smart.at(offset), output.records, id.file_group, output.projected_pair);
    } else
        impl_->add(batch.reads.at(offset), output.records, id.ordinal, output.projected_pair,
                   output.barcode_writer.get());
}
void Processor::barcodeOnly(const BarcodeBatch& batch, ProjectedOutput& output, std::uint64_t ordinal) {
    BarcodeParts parts;
    if (!impl_->smart) impl_->barcodes.extract(batch.reads.at(ordinal - batch.first), &parts, false);
    (*output.barcode_writer)(parts.cb, parts.umi);
}
void Processor::appendCorrected(std::uint64_t ordinal, std::string& bytes) const {
    impl_->tags.append(ordinal, impl_->barcodes, impl_->options.umi_len, bytes);
}
void Processor::addQuality(const BarcodeBatch& batch) {
    increment(impl_->quality.rna_q30, batch.rna_q30);
    increment(impl_->quality.rna_total, batch.rna_bases);
}
void Processor::write(const std::string& prefix, const StatsDelta& totals,
                      std::span<const std::byte> table) {
    impl_->write(prefix, totals, table);
}

} // namespace krinon::star2711b::solo
