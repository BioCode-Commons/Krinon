#include "processor.hpp"
#include "matrix.hpp"
#include "read_tags.hpp"
#include "../quantification/transcript_index.hpp"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>

namespace krinon::star2711b::solo {
namespace {

template<std::size_t N>
struct StoredHit {
    std::uint64_t cell;
    std::uint32_t umi;
    std::array<int,N> gene;
    std::uint32_t ordinal;
};
using Hit=StoredHit<featureNames.size()>;
struct Pending {
    Hit hit;
    std::array<char,31> cb,quality;
};
constexpr auto requires_exact=std::uint64_t{1}<<63;

// Use anonymous files only after a partition fills. The common case keeps
// one compact record for each molecule, without FASTQ or alignment strings.
template<class T>
class Partition {
    static constexpr std::size_t capacity=(1<<20)/sizeof(T);
    std::mutex mutex_;
    std::unique_ptr<std::FILE,decltype(&std::fclose)> file_{nullptr,&std::fclose};
    std::size_t saved_=0;
    std::vector<T> buffer_;
public:
    void push(const T& hit) {
        std::lock_guard lock(mutex_);
        if (buffer_.size()==capacity) {
            if (!file_) file_.reset(std::tmpfile());
            if (!file_ || std::fwrite(buffer_.data(),sizeof(T),capacity,file_.get())!=capacity)
                throw std::runtime_error("cannot spill single-cell records");
            saved_+=capacity;
            buffer_.clear();
        }
        buffer_.push_back(hit);
    }
    template<class Consume>
    void drain(Consume consume) {
        if (file_) {
            if (std::fseek(file_.get(),0,SEEK_SET)) throw std::runtime_error("cannot rewind single-cell records");
            std::vector<T> chunk(capacity);
            for (std::size_t i=0;i<saved_;i+=capacity) {
                if (std::fread(chunk.data(),sizeof(T),capacity,file_.get())!=capacity)
                    throw std::runtime_error("cannot read single-cell records");
                consume(chunk);
            }
            file_.reset();
        }
        consume(buffer_);
    }
    std::vector<T> take() {
        if (!file_) return std::move(buffer_);
        std::vector<T> result;
        result.reserve(saved_+buffer_.size());
        drain([&](const auto& part){result.insert(result.end(),part.begin(),part.end());});
        return result;
    }
};

void increment(std::uint64_t& x,std::uint64_t delta=1) {
    std::atomic_ref(x).fetch_add(delta,std::memory_order_relaxed);
}

} // namespace

struct Processor::Impl {
    const SoloOptions options;
    Barcodes barcodes;
    ReadTags tags;
    const GeneIndex& genes;
    std::unique_ptr<TranscriptIndex> transcripts;
    unsigned threads;
    BarcodeStats stats{};
    QualityStats quality{};
    std::array<FeatureStats,featureNames.size()> feature{};
    // Preserve the smaller on-disk record for one or two requested features.
    std::array<Partition<StoredHit<2>>,128> compact;
    std::array<Partition<Hit>,128> extended;
    bool small() const { return options.features.size()<=2; }
    Partition<Pending> unresolved;
    using Result=std::array<std::vector<Column>,featureNames.size()>;

    Impl(const SoloOptions& opt,const std::filesystem::path& dir,const ReferenceMetadata& ref,
         const GeneIndex& index,unsigned n) :
        options(opt),barcodes(options),genes(index),threads(std::clamp(n,1u,8u)) {
        if (opt.has(GeneFeature::Gene) || opt.has(GeneFeature::ExonFirst) || opt.has(GeneFeature::Ex50pAS))
            transcripts=std::make_unique<TranscriptIndex>(dir,ref,index.genes().size());
    }

    void store(const Hit& h) {
        const auto key=(h.cell&~requires_exact)*11400714819323198485ull;
        if (small()) compact[key>>57].push({h.cell,h.umi,{h.gene[0],h.gene[1]},h.ordinal});
        else extended[key>>57].push(h);
    }
    void rejected(const auto& h,FeatureStatus status) {
        for (std::size_t i=0;i<options.features.size();++i)
            if (h.gene[i]>=0) increment(feature[i][status]);
    }
    int assignment(GeneFeature mode,std::span<const SamRecord> records,std::optional<int>& exonic) const {
        if (mode==GeneFeature::Full) return genes.assign(records).gene[options.strand];
        if (mode==GeneFeature::Ex50pAS) return transcripts->exonPriority(records,options.strand);
        if (!exonic) exonic=transcripts->assign(records).gene[options.strand];
        if (mode==GeneFeature::ExonFirst && *exonic==GeneAssignment::missing)
            return genes.containing(records).gene[options.strand];
        return *exonic;
    }
    void geneTags(std::span<SamRecord> records,int gene,bool multi) const {
        for (std::size_t i=0,j=0;i<records.size();i=j) {
            while (j<records.size() && records[j].alignment_ordinal==records[i].alignment_ordinal) ++j;
            auto hit=records.subspan(i,j-i);
            std::optional<int> exonic;
            const bool unique=gene>=0 && (!multi || assignment(options.features.front(),hit,exonic)==gene);
            for (auto& r : hit) if (!(r.flag&4)) {
                r.tags.push_back({{'G','X'},'Z',unique ? genes.genes()[gene].id : "-"});
                r.tags.push_back({{'G','N'},'Z',unique ? genes.genes()[gene].name : "-"});
            }
        }
    }
    void add(const BarcodeRead& read,std::span<SamRecord> records,std::uint64_t ordinal) {
        auto m=barcodes.extract(read);
        increment(quality.barcode_q30,m.q30);
        if (barcodes.known()) increment(stats[m.status]);
        if (!options.raw_tags.empty()) appendBarcodeTags(options,barcodes,read,m,records);
        if (options.tag_only || (m.status<Exact && !options.gene_tags)) return;
        if (options.corrected && ordinal>UINT32_MAX)
            throw std::length_error("corrected BAM tags support up to 2^32 fragments");
        bool mapped=false,multi=false;
        for (const auto& r : records) if (!(r.flag&4)) {
            mapped=true;
            multi|=r.alignment_ordinal!=0;
        }
        Hit h{m.cell,m.umi,{},std::uint32_t(ordinal)};
        h.gene.fill(GeneAssignment::missing);
        std::optional<int> exonic;
        bool assigned=false;
        for (std::size_t i=0;i<options.features.size();++i) {
            auto& counts=feature[i];
            if (!mapped) { if (m.status>=Exact) increment(counts[Unmapped]); continue; }
            const auto g=h.gene[i]=assignment(options.features[i],records,exonic);
            assigned|=g>=0;
            if (i==0 && options.gene_tags) geneTags(records,g,multi);
            if (m.status<Exact) continue;
            if (g==GeneAssignment::missing) increment(counts[Missing]);
            else if (g==GeneAssignment::ambiguous) {
                increment(counts[Ambiguous]);
                if (multi) increment(counts[AmbiguousMulti]);
            } else if (m.status==Exact) increment(counts[ExactMatch]);
        }
        if (m.status<Exact || (!options.corrected && !assigned)) return;
        if (m.status==Multiple) {
            Pending p{h};
            const auto len=std::min<std::size_t>(options.cb_len,
                read.sequence.size()-std::min<std::size_t>(read.sequence.size(),options.cb_start-1));
            p.cb.fill('N'); p.quality.fill('H');
            if (len) {
                std::copy_n(read.sequence.data()+options.cb_start-1,len,p.cb.data());
                std::copy_n(read.quality.data()+options.cb_start-1,len,p.quality.data());
            }
            unresolved.push(p);
        } else {
            if (m.status==Single) h.cell|=requires_exact;
            store(h);
        }
    }
    void process(auto& partition,Result& columns) {
        auto hits=partition.take();
        std::erase_if(hits,[&](auto& h) {
            if (!(h.cell&requires_exact)) return false;
            h.cell&=~requires_exact;
            if (barcodes.accept(h.cell)) return false;
            rejected(h,Unsupported);
            return true;
        });
        std::sort(hits.begin(),hits.end(),[](const auto& a,const auto& b){return a.cell<b.cell;});
        std::vector<Molecule> molecules;
        UmiCorrections changes;
        for (std::size_t begin=0,end=0;begin<hits.size();begin=end) {
            const auto cell=hits[begin].cell;
            while (end<hits.size() && hits[end].cell==cell) ++end;
            for (std::size_t i=0;i<options.features.size();++i) {
                molecules.clear();
                for (auto j=begin;j<end;++j) {
                    const auto g=hits[j].gene[i];
                    if (g>=0) molecules.push_back({std::uint32_t(g),hits[j].umi,1});
                }
                const bool record=options.corrected && i==0;
                if (record) changes.clear();
                if (!molecules.empty())
                    columns[i].push_back(countMolecules(cell,molecules,options,record ? &changes : nullptr));
                if (!record) continue;
                for (auto j=begin;j<end;++j) {
                    const auto& h=hits[j];
                    const auto g=h.gene[i];
                    auto umi=h.umi;
                    if (g>=0) {
                        const auto key=(std::uint64_t(g)<<32)|umi;
                        if (auto it=changes.find(key);it!=changes.end()) umi=it->second;
                        if (options.filtering==UmiFilter::CellRanger) {
                            const auto wanted=std::pair{std::uint32_t(g),umi};
                            auto it=std::lower_bound(molecules.begin(),molecules.end(),wanted,[](auto m,auto p) {
                                return std::pair{m.gene,m.umi}<p;
                            });
                            if (it==molecules.end() || it->gene!=wanted.first || it->umi!=umi) umi=UINT32_MAX;
                        }
                    }
                    tags.set(h.ordinal,cell,umi);
                }
            }
        }
    }
    void write(const std::string& prefix,const StatsDelta& totals) {
        const std::filesystem::path dir(prefix+options.names[0]);
        std::filesystem::create_directories(dir);
        writeBarcodeStats(dir/"Barcodes.stats",stats);
        if (options.tag_only) return;
        if (options.corrected) tags.resize(totals.reads);
        unresolved.drain([&](auto& part) {
            for (auto& p : part) {
                p.hit.cell=barcodes.resolve({p.cb.data(),options.cb_len},{p.quality.data(),options.cb_len});
                if (p.hit.cell==UINT64_MAX) rejected(p.hit,Unresolved);
                else store(p.hit);
            }
        });
        std::atomic<std::size_t> next{};
        std::vector<Result> local(threads);
        std::vector<std::exception_ptr> failures(threads);
        std::vector<std::jthread> pool;
        for (unsigned t=0;t<threads;++t) pool.emplace_back([&,t] {
            try {
                for (;;) {
                    const auto k=next.fetch_add(1);
                    if (k>=compact.size()) break;
                    if (small()) process(compact[k],local[t]);
                    else process(extended[k],local[t]);
                }
            } catch (...) {
                failures[t]=std::current_exception();
                next.store(compact.size());
            }
        });
        pool.clear();
        for (auto& e : failures) if (e) std::rethrow_exception(e);
        for (std::size_t i=0;i<options.features.size();++i) {
            const auto name=featureNames[static_cast<unsigned>(options.features[i])];
            auto& columns=local[0][i];
            for (unsigned t=1;t<threads;++t)
                for (auto& col : local[t][i]) columns.push_back(std::move(col));
            writeFeature(dir/name,name,options,barcodes,genes.genes(),columns,feature[i],stats,quality,totals);
        }
    }
};

Processor::Processor(const SoloOptions& opt,const std::filesystem::path& dir,const ReferenceMetadata& ref,
                     const GeneIndex& genes,unsigned threads)
    : impl_(std::make_unique<Impl>(opt,dir,ref,genes,threads)) {}
Processor::~Processor()=default;
void Processor::add(const BarcodeRead& read,std::span<SamRecord> records,std::uint64_t ordinal) {
    impl_->add(read,records,ordinal);
}
void Processor::appendCorrected(std::uint64_t ordinal,std::string& bytes) const {
    impl_->tags.append(ordinal,impl_->barcodes,impl_->options.umi_len,bytes);
}
void Processor::addQuality(const BarcodeBatch& batch) {
    increment(impl_->quality.rna_q30,batch.rna_q30);
    increment(impl_->quality.rna_total,batch.rna_bases);
}
void Processor::write(const std::string& prefix,const StatsDelta& totals) { impl_->write(prefix,totals); }

} // namespace krinon::star2711b::solo
