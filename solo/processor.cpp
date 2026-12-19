#include "processor.hpp"
#include "matrix.hpp"
#include "../quantification/transcript_index.hpp"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace krinon::star2711b::solo {
namespace {

struct Hit {
    std::uint64_t cell;
    std::uint32_t umi;
    std::array<int,2> gene;
};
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
    const GeneIndex& genes;
    std::unique_ptr<TranscriptIndex> transcripts;
    unsigned threads;
    BarcodeStats stats{};
    QualityStats quality{};
    std::array<FeatureStats,2> feature{};
    std::array<Partition<Hit>,128> partitions;
    Partition<Pending> unresolved;
    using Result=std::array<std::vector<Column>,2>;

    Impl(const SoloOptions& opt,const std::filesystem::path& dir,const ReferenceMetadata& ref,
         const GeneIndex& index,unsigned n) :
        options(opt),barcodes(options),genes(index),threads(std::clamp(n,1u,8u)) {
        if (opt.gene) transcripts=std::make_unique<TranscriptIndex>(dir,ref,index.genes().size());
    }

    void store(const Hit& h) {
        const auto key=(h.cell&~requires_exact)*11400714819323198485ull;
        partitions[key>>57].push(h);
    }
    void rejected(const Hit& h,FeatureStatus status) {
        for (int i=0;i<2;++i) if (h.gene[i]>=0) increment(feature[i][status]);
    }
    void add(const BarcodeRead& read,std::span<const SamRecord> records) {
        auto m=barcodes.extract(read);
        increment(quality.barcode_q30,m.q30);
        if (barcodes.known()) increment(stats[m.status]);
        if (m.status<Exact) return;
        bool mapped=false,multi=false;
        for (const auto& r : records) if (!(r.flag&4)) {
            mapped=true;
            multi|=r.alignment_ordinal!=0;
        }
        Hit h{m.cell,m.umi,{-1,-1}};
        for (int i=0;i<2;++i) {
            if (!(i ? options.full : options.gene)) continue;
            auto& counts=feature[i];
            if (!mapped) { increment(counts[Unmapped]); continue; }
            const auto assignment=i ? genes.assign(records) : transcripts->assign(records);
            const auto g=h.gene[i]=assignment.gene[options.strand];
            if (g==GeneAssignment::missing) increment(counts[Missing]);
            else if (g==GeneAssignment::ambiguous) {
                increment(counts[Ambiguous]);
                if (multi) increment(counts[AmbiguousMulti]);
            } else if (m.status==Exact) increment(counts[ExactMatch]);
        }
        if (h.gene[0]<0 && h.gene[1]<0) return;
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
    void process(Partition<Hit>& partition,Result& columns) {
        auto hits=partition.take();
        std::erase_if(hits,[&](Hit& h) {
            if (!(h.cell&requires_exact)) return false;
            h.cell&=~requires_exact;
            if (barcodes.accept(h.cell)) return false;
            rejected(h,Unsupported);
            return true;
        });
        std::sort(hits.begin(),hits.end(),[](const auto& a,const auto& b){return a.cell<b.cell;});
        std::vector<Molecule> molecules;
        for (std::size_t begin=0,end=0;begin<hits.size();begin=end) {
            const auto cell=hits[begin].cell;
            while (end<hits.size() && hits[end].cell==cell) ++end;
            for (int i=0;i<2;++i) {
                if (!(i ? options.full : options.gene)) continue;
                molecules.clear();
                for (auto j=begin;j<end;++j) {
                    const auto g=hits[j].gene[i];
                    if (g>=0) molecules.push_back({std::uint32_t(g),hits[j].umi,1});
                }
                if (!molecules.empty()) columns[i].push_back(countMolecules(cell,molecules,options));
            }
        }
    }
    void write(const std::string& prefix,const StatsDelta& totals) {
        const std::filesystem::path dir(prefix+options.names[0]);
        std::filesystem::create_directories(dir);
        writeBarcodeStats(dir/"Barcodes.stats",stats);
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
                    if (k>=partitions.size()) break;
                    process(partitions[k],local[t]);
                }
            } catch (...) {
                failures[t]=std::current_exception();
                next.store(partitions.size());
            }
        });
        pool.clear();
        for (auto& e : failures) if (e) std::rethrow_exception(e);
        for (int i=0;i<2;++i) {
            if (!(i ? options.full : options.gene)) continue;
            const auto name=i ? "GeneFull" : "Gene";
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
void Processor::add(const BarcodeRead& read,std::span<const SamRecord> records) { impl_->add(read,records); }
void Processor::addQuality(const BarcodeBatch& batch) {
    increment(impl_->quality.rna_q30,batch.rna_q30);
    increment(impl_->quality.rna_total,batch.rna_bases);
}
void Processor::write(const std::string& prefix,const StatsDelta& totals) { impl_->write(prefix,totals); }

} // namespace krinon::star2711b::solo
