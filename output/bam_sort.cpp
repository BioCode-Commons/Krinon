#include "../common/directories.hpp"
#include "target.hpp"
#include "bam_sort.hpp"
#include "bgzf.hpp"

#include <algorithm>
#include <atomic>
#include <array>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <tuple>

namespace krinon::star2711b {
namespace {
namespace fs = std::filesystem;
constexpr std::size_t token = 12;
constexpr std::uint64_t mib = 1ull << 20;

struct Scratch {
    fs::path path;
    bool keep;
    Scratch(const fs::path& parent,bool preserve) : keep(preserve) {
        if (!parent.empty()) krinon::star2711b::createRunDirectories(parent);
        auto name = (parent / "krinon-sort-XXXXXX").string();
        if (!::mkdtemp(name.data())) throw std::runtime_error("cannot create private BAM sort directory");
        path = name;
    }
    ~Scratch() {
        if (keep) return;
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
};

void open(std::ofstream& out, const fs::path& file) {
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(file, std::ios::binary);
}
std::uint32_t word(const char* p) {
    auto b = reinterpret_cast<const unsigned char*>(p);
    return std::uint32_t(b[0]) | (std::uint32_t(b[1])<<8) | (std::uint32_t(b[2])<<16) |
           (std::uint32_t(b[3])<<24);
}
RecordLocation location(const char* row, std::uint32_t offset=0) {
    const auto* bam = row + token;
    RecordLocation r{(std::uint64_t(word(bam+4))<<32) | word(bam+8),0,0,offset};
    std::memcpy(&r.ordinal, row, 8);
    std::memcpy(&r.suborder, row+8, 4);
    return r;
}
std::size_t sizeOf(const char* bam) { return std::size_t(word(bam))+4; }
auto key(const RecordLocation& r) { return std::tie(r.coordinate,r.ordinal,r.suborder); }

// Store the read ordinal and record index only in scratch. The BAM core
// already carries the coordinate, so there is no second coordinate array.
struct Summary {
    std::uint64_t bytes{}, count{};
    RecordLocation lo{}, hi{};
    void observe(const RecordLocation& loc) {
        if (!count || key(loc) < key(lo)) lo = loc;
        if (!count || key(hi) < key(loc)) hi = loc;
        ++count;
    }
    void combine(const Summary& summary) {
        if (!count || key(summary.lo) < key(lo)) lo = summary.lo;
        if (!count || key(summary.hi) > key(hi)) hi = summary.hi;
        count += summary.count;
    }
};
struct Bin : Summary {
    fs::path file;
    std::ofstream out;
    void append(std::string_view chunk) {
        if (!out.is_open()) open(out,file);
        out.write(chunk.data(), chunk.size());
        bytes += chunk.size();
    }
    void close() { if (out.is_open()) out.close(); }
};

class PartWriter {
    BgzfEncoder encoder_;
    std::ofstream output_;
    std::string raw_, compressed_;
    const SortedTags& tags_;
public:
    PartWriter(const fs::path& path, int compression,const SortedTags& tags) : encoder_(compression),tags_(tags) {
        open(output_, path);
    }
    void emit(const char* p,std::uint64_t ordinal) {
        const auto start=raw_.size();
        raw_.append(p, sizeOf(p));
        if (tags_) {
            tags_(ordinal,raw_);
            const auto size=raw_.size()-start-4;
            if (size>INT32_MAX) throw std::length_error("BAM record too large after adding tags");
            for (unsigned i=0;i<4;++i) raw_[start+i]=char(size>>(8*i));
        }
        if (raw_.size() >= 65280*4) flush(false);
    }
    void flush(bool finish) {
        const auto size = finish ? raw_.size() : raw_.size() / 65280 * 65280;
        if (size) {
            encoder_.compress(std::string_view(raw_).substr(0,size),compressed_);
            output_.write(compressed_.data(),compressed_.size());
            raw_.erase(0,size);
        }
        if (finish) output_.close();
    }
};

// Reads without coordinates have a known final order. The scatter step
// preserves that order within each input batch. Keep a small index of those
// byte ranges, so no worker needs to sort or rewrite the entire unmapped bin.
class UnplacedRuns {
    struct Run {
        std::uint64_t offset, bytes, first, last;
    };
    struct Part { std::size_t first, end; };
    std::vector<Run> runs_;
    std::vector<Part> parts_;
    fs::path source_;
    std::size_t base_=0;
    bool ordered_=true;
public:
    void observe(const Bin& bin,const Summary& chunk,bool ordered) {
        ordered_ &= ordered;
        runs_.push_back({bin.bytes,chunk.bytes,chunk.lo.ordinal,chunk.hi.ordinal});
    }
    void plan(std::vector<Bin>& bins,std::uint64_t budget) {
        base_=bins.size();
        auto& tail=bins.back();
        if (runs_.empty() || !ordered_) return;
        std::sort(runs_.begin(),runs_.end(),[](Run a,Run b) { return a.first<b.first; });
        std::uint64_t max_bytes=0;
        for (std::size_t i=0;i<runs_.size();++i) {
            max_bytes=std::max(max_bytes,runs_[i].bytes);
            if (i && runs_[i].first<=runs_[i-1].last) return;
        }
        // Small memory budgets and callers without contiguous batches can
        // still use the general recursive sorter.
        if (max_bytes>budget) return;
        source_=tail.file;
        tail.count=0;
        for (std::size_t i=0,end=0;i<runs_.size();i=end) {
            std::uint64_t bytes=0;
            do { bytes+=runs_[end++].bytes; } while (end<runs_.size() && bytes<64*mib);
            auto& part=bins.emplace_back();
            part.file=source_.string()+"-unplaced-"+std::to_string(i);
            part.bytes=bytes;
            part.count=end-i;
            parts_.push_back({i,end});
        }
    }
    bool handles(std::size_t id) const { return id>=base_; }
    void emit(std::size_t id,PartWriter& writer) const {
        std::ifstream input;
        input.exceptions(std::ios::badbit | std::ios::failbit);
        input.open(source_,std::ios::binary);
        const auto [begin,end]=parts_[id-base_];
        std::uint64_t largest=0;
        for (auto i=begin;i<end;++i) largest=std::max(largest,runs_[i].bytes);
        auto data=std::make_unique_for_overwrite<char[]>(largest);
        std::uint64_t pos=0;
        for (auto i=begin;i<end;++i) {
            const auto& r=runs_[i];
            if (pos!=r.offset) input.seekg(r.offset);
            input.read(data.get(),r.bytes);
            pos=r.offset+r.bytes;
            for (std::size_t j=0;j<r.bytes;) {
                std::uint64_t ordinal;
                std::memcpy(&ordinal,data.get()+j,8);
                const auto* bam=data.get()+j+token;
                writer.emit(bam,ordinal);
                j+=token+sizeOf(bam);
            }
        }
    }
};

// Split the first differing field, using the observed range. When all
// coordinates coincide (including unmapped reads), partition by input order.
struct Partition {
    static constexpr unsigned fanout = 64;
    unsigned field;
    std::uint64_t base, step;
    Partition(const RecordLocation& a, const RecordLocation& b) {
        field = a.coordinate != b.coordinate ? 0 : a.ordinal != b.ordinal ? 1 : 2;
        base = value(a);
        if (base == value(b)) throw std::logic_error("duplicate BAM ordering keys");
        step = (value(b)-base)/fanout+1;
    }
    std::uint64_t value(const RecordLocation& v) const {
        return field == 0 ? v.coordinate : field == 1 ? v.ordinal : v.suborder;
    }
    unsigned operator()(const RecordLocation& v) const { return (value(v)-base)/step; }
};

void sortBin(Bin& bin, std::uint64_t budget, PartWriter& writer, bool keep) {
    if (!bin.count) return;
    std::ifstream in;
    in.exceptions(std::ios::badbit | std::ios::failbit);
    in.open(bin.file,std::ios::binary);
    if (bin.bytes <= UINT32_MAX && bin.bytes + bin.count*sizeof(RecordLocation) <= budget) {
        auto storage=std::make_unique_for_overwrite<char[]>(bin.bytes);
        in.read(storage.get(),bin.bytes);
        std::string_view rows(storage.get(),bin.bytes);
        in.close();
        if (!keep) fs::remove(bin.file);
        std::vector<RecordLocation> order;
        order.reserve(bin.count);
        for (std::size_t i=0; i<rows.size();) {
            order.push_back(location(rows.data()+i, i+token));
            i += token + sizeOf(rows.data()+i+token);
        }
        std::sort(order.begin(),order.end(),[](const auto& a,const auto& b) { return key(a) < key(b); });
        for (const auto& item : order) writer.emit(rows.data()+item.offset,item.ordinal);
        return;
    }
    if (bin.count == 1) throw std::runtime_error("limitBAMsortRAM cannot hold one BAM record");
    const Partition partition(bin.lo,bin.hi);
    std::vector<Bin> parts(Partition::fanout);
    for (unsigned i=0; i<parts.size(); ++i) parts[i].file = bin.file.string()+"."+std::to_string(i);
    std::string row;
    for (std::uint64_t i=0; i<bin.count; ++i) {
        row.resize(token+4);
        in.read(row.data(),row.size());
        const auto n=word(row.data()+token);
        row.resize(token+4+n);
        in.read(row.data()+token+4,n);
        const auto loc=location(row.data());
        auto& target = parts[partition(loc)];
        target.observe(loc);
        target.append(row);
    }
    in.close();
    if (!keep) fs::remove(bin.file);
    for (auto& part : parts) part.close();
    for (auto& part : parts) sortBin(part,budget,writer,keep);
}
} // namespace

struct BamSort::Impl {
    Scratch tmp;
    AlignmentTarget output;
    unsigned threads;
    int compression;
    std::uint64_t budget, width;
    std::vector<std::uint64_t> starts;
    std::vector<Bin> bins;
    UnplacedRuns unplaced;
    std::mutex mutex;
    std::array<std::mutex,64> locks;

    Impl(const fs::path& target, const OutputOptions& o, const ReferenceMetadata& metadata, unsigned n)
        : tmp(o.temp_dir.empty() ? target.parent_path() : o.temp_dir,o.keep_temp),
          threads(o.sort_threads ? o.sort_threads : std::min(6u,n)), compression(o.compression) {
        const auto memory = o.sort_memory ? o.sort_memory : 16384*mib;
        threads = std::min<std::uint64_t>(threads,std::max<std::uint64_t>(1,memory/mib));
        budget = memory/threads;
        const auto count = std::max(o.bins, 3*threads);
        std::uint64_t total=0;
        for (const auto& chr : metadata.chromosomes) {
            starts.push_back(total);
            total += chr.length;
        }
        width = total/count+1;
        bins.resize(count+1);
        for (std::size_t i=0; i<bins.size(); ++i) bins[i].file=tmp.path/std::to_string(i);
        output.open(target,o.stdout_mode==OutputOptions::Sorted);
    }
    void write(std::string_view data) { output.write(data.data(),data.size()); }
    unsigned bucket(const RecordLocation& rec) const {
        if (rec.coordinate==UINT64_MAX) return bins.size()-1;
        return (starts[rec.coordinate>>32]+std::uint32_t(rec.coordinate))/width;
    }
    fs::path partFile(std::size_t i) const { return bins[i].file.string()+".bgzf"; }
};

BamSort::BamSort(const fs::path& target, const OutputOptions& options,
                 const ReferenceMetadata& metadata, unsigned threads)
    : impl_(std::make_unique<Impl>(target,options,metadata,threads)) {}
BamSort::~BamSort() = default;

void BamSort::begin(std::string_view header) {
    std::string compressed;
    BgzfEncoder(impl_->compression).compress(header,compressed);
    impl_->write(compressed);
}

void BamSort::add(const OutputBatch& batch) {
    auto& s=*impl_;
    if (batch.locations.empty()) return;
    // Count and scatter into a single allocation per batch. Perform both
    // passes on the producer, then lock only the destination being written.
    struct Region : Summary { std::size_t next{}; };
    std::vector<Region> regions(s.bins.size());
    bool ordered=true;
    for (const auto& r : batch.locations) {
        auto& part = regions[s.bucket(r)];
        if (r.coordinate==UINT64_MAX && part.count && key(r)<=key(part.hi)) ordered=false;
        part.observe(r);
        part.bytes += token + sizeOf(batch.data.data()+r.offset);
    }
    std::size_t space = 0;
    for (auto& part : regions) { part.next = space; space += part.bytes; }
    auto data = std::make_unique_for_overwrite<char[]>(space);
    for (const auto& r : batch.locations) {
        auto& pos = regions[s.bucket(r)].next;
        const auto* src = batch.data.data()+r.offset;
        const auto n = sizeOf(src);
        std::memcpy(data.get()+pos,&r.ordinal,8);
        std::memcpy(data.get()+pos+8,&r.suborder,4);
        std::memcpy(data.get()+pos+token,src,n);
        pos += token+n;
    }
    for (std::size_t i=0; i<regions.size(); ++i) {
        const auto& part = regions[i];
        if (!part.count) continue;
        std::lock_guard lock(s.locks[i%s.locks.size()]);
        if (i+1==regions.size()) s.unplaced.observe(s.bins[i],part,ordered);
        s.bins[i].combine(part);
        s.bins[i].append(std::string_view(data.get()+part.next-part.bytes,part.bytes));
    }
}

void BamSort::finish(const SortedTags& tags) {
    auto& s=*impl_;
    std::vector<std::size_t> jobs;
    for (auto& bin : s.bins) bin.close();
    s.unplaced.plan(s.bins,s.budget);
    for (std::size_t i=0;i<s.bins.size();++i)
        if (s.bins[i].count) jobs.push_back(i);
    // Give the most expensive bins a head start. Parts are concatenated
    // by reference coordinate, independent of which worker finishes first.
    std::sort(jobs.begin(),jobs.end(),[&](auto a,auto b) { return s.bins[a].bytes>s.bins[b].bytes; });
    std::atomic<std::size_t> next{};
    std::exception_ptr failure;
    std::vector<std::jthread> workers;
    for (std::size_t i=0; i<std::min<std::size_t>(s.threads,jobs.size()); ++i) {
        workers.emplace_back([&] {
            try {
                for (;;) {
                    const auto k=next.fetch_add(1);
                    if (k>=jobs.size()) return;
                    const auto id=jobs[k];
                    PartWriter writer(s.partFile(id),s.compression,tags);
                    if (s.unplaced.handles(id)) s.unplaced.emit(id,writer);
                    else sortBin(s.bins[id],s.budget,writer,s.tmp.keep);
                    writer.flush(true);
                }
            } catch (...) {
                std::lock_guard lock(s.mutex);
                if (!failure) failure=std::current_exception();
                next.store(jobs.size());
            }
        });
    }
    workers.clear();
    if (failure) std::rethrow_exception(failure);
    auto buffer = std::make_unique_for_overwrite<char[]>(mib);
    for (std::size_t i=0; i<s.bins.size(); ++i) {
        if (!s.bins[i].count) continue;
        std::ifstream in(s.partFile(i),std::ios::binary);
        in.exceptions(std::ios::badbit);
        if (!in) throw std::runtime_error("cannot open sorted BAM part");
        while (in.read(buffer.get(),mib) || in.gcount())
            s.output.write(buffer.get(),in.gcount());
        in.close();
        if (!s.tmp.keep) fs::remove(s.partFile(i));
    }
    s.write(BgzfEncoder::eof());
    s.output.close();
}

} // namespace krinon::star2711b
