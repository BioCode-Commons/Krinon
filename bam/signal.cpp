#include "processing.hpp"
#include "reader.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdio>
#include <memory>
#include <fstream>
#include <future>
#include <map>
#include <stdexcept>

namespace krinon::star2711b::bam {
namespace {

// Retain runs of equal coverage until the RPM denominator is known. Memory then scales with the
// number of intervals and the BAM reader makes a single pass.
struct Interval { std::uint32_t begin,end; double value; };
class Track {
    static constexpr auto close=[](std::FILE* f) noexcept { std::fclose(f); };
    std::unique_ptr<std::FILE,decltype(close)> file_;
    std::vector<Interval> runs_;
    Interval last_{};

    void save(Interval item) {
        runs_.push_back(item);
        if (runs_.size()<65536) return;
        if (!file_) file_.reset(std::tmpfile());
        if (!file_ || std::fwrite(runs_.data(),sizeof(item),runs_.size(),file_.get())!=runs_.size())
            throw std::runtime_error("cannot save temporary signal intervals");
        runs_.clear();
    }
    void flush() {
        if (last_.value!=0) save(last_);
        last_={};
    }
public:
    void chromosome(unsigned id) {
        flush();
        save({id,id,0}); // Zero-length marker for every strand, including zero coverage.
    }
    void add(const double* p,unsigned n,std::uint32_t base) {
        for (unsigned i=0;i<n;) {
            const auto start=i;
            const auto value=p[i++];
            while (i<n && p[i]==value) ++i;
            if (!value) continue;
            if (last_.end==base+start && last_.value==value) last_.end=base+i;
            else { flush(); last_={base+start,base+i,value}; }
        }
    }
    void write(const std::string& path,const std::vector<Reference>& refs,
               const SignalOptions& options,double factor) {
        flush();
        std::ofstream out;
        out.exceptions(std::ios::failbit|std::ios::badbit);
        out.open(path);
        std::string buffer;
        buffer.reserve(1<<20);
        std::string_view chromosome;
        const auto append=[&](std::uint32_t pos) {
            char digits[16];
            buffer.append(digits,std::to_chars(digits,digits+sizeof(digits),pos).ptr);
            buffer+='\t';
        };
        const auto print=[&](Interval item) {
            if (item.begin==item.end) {
                chromosome=refs.at(item.begin).name;
                if (options.format==SignalOptions::Wiggle) {
                    buffer+="variableStep chrom=";
                    buffer+=chromosome;
                    buffer+='\n';
                }
                return;
            }
            char digits[96];
            auto result=std::to_chars(digits,digits+sizeof(digits),item.value*factor,
                options.rpm ? std::chars_format::fixed : std::chars_format::general,options.rpm ? 5 : 6);
            if (result.ec!=std::errc{}) throw std::runtime_error("cannot format coverage");
            const std::string_view value(digits,result.ptr-digits);
            if (options.format==SignalOptions::BedGraph) {
                buffer+=chromosome;
                buffer+='\t';
                append(item.begin);
                append(item.end);
                buffer+=value;
                buffer+='\n';
            } else {
                for (auto k=item.begin;k<item.end;++k) {
                    append(k+1);
                    buffer+=value;
                    buffer+='\n';
                    if (buffer.size()>=1<<19) { out<<buffer; buffer.clear(); }
                }
            }
            if (buffer.size()>=1<<19) { out<<buffer; buffer.clear(); }
        };
        if (file_) {
            if (std::fseek(file_.get(),0,SEEK_SET)) throw std::runtime_error("cannot rewind signal intervals");
            std::array<Interval,4096> part;
            while (auto n=std::fread(part.data(),sizeof(Interval),part.size(),file_.get()))
                for (std::size_t j=0;j<n;++j) print(part[j]);
            if (std::ferror(file_.get())) throw std::runtime_error("cannot load signal intervals");
        }
        for (auto item : runs_) print(item);
        out<<buffer;
        out.close();
    }
};

class Coverage {
    static constexpr unsigned size=1024;
    struct Page { std::array<std::array<double,size>,4> values{}; };
    std::map<unsigned,std::unique_ptr<Page>> pages_;
    std::array<Track,4> tracks_;
    unsigned count_,limit_=0;
    unsigned cached_index_=UINT32_MAX;
    Page* cached_=nullptr;
    std::unique_ptr<Page> spare_;

public:
    explicit Coverage(bool stranded) :count_(stranded ? 4 : 2) {}
    void advance(unsigned base) {
        while (!pages_.empty() && pages_.begin()->first<base/size) {
            auto node=pages_.extract(pages_.begin());
            const auto start=node.key()*size;
            if (node.key()==cached_index_) cached_=nullptr;
            spare_=std::move(node.mapped());
            for (unsigned i=0;i<count_;++i)
                tracks_[i].add(spare_->values[i].data(),std::min(size,limit_-start),start);
        }
    }
    void chromosome(unsigned id,unsigned length) {
        advance(UINT32_MAX);
        limit_=length;
        for (unsigned i=0;i<count_;++i) tracks_[i].chromosome(id);
    }
    void add(unsigned pos,unsigned length,unsigned strand,double weight) {
        if (pos>limit_ || length>limit_-pos) throw std::runtime_error("BAM alignment outside reference");
        while (length) {
            const auto index=pos/size,offset=pos%size;
            if (!cached_ || index!=cached_index_) {
                auto& page=pages_[index];
                if (!page) {
                    if (spare_) {
                        page=std::move(spare_);
                        for (unsigned j=0;j<count_;++j) page->values[j].fill(0);
                    } else page=std::make_unique<Page>();
                }
                cached_index_=index;
                cached_=page.get();
            }
            const auto n=std::min(length,size-offset);
            auto* unique=cached_->values[2*strand].data()+offset;
            auto* both=cached_->values[2*strand+1].data()+offset;
            // Keep BAM addition order for fractional weights. Difference
            // arrays can split equal bedGraph intervals due to roundoff.
            if (weight==1) for (unsigned j=0;j<n;++j) ++unique[j];
            for (unsigned j=0;j<n;++j) both[j]+=weight;
            pos+=n;
            length-=n;
        }
    }
    void finish(const std::string& prefix,const std::vector<Reference>& refs,const SignalOptions& options,
                unsigned threads,double unique,double multiple) {
        advance(UINT32_MAX);
        std::vector<std::future<void>> jobs;
        for (unsigned i=0;i<count_;++i) {
            if (jobs.size()==threads) { jobs.front().get(); jobs.erase(jobs.begin()); }
            jobs.emplace_back(std::async(threads>1 ? std::launch::async : std::launch::deferred,[&,i] {
                const auto path=prefix+"Signal."+(i%2 ? "UniqueMultiple" : "Unique")+
                    (i>=2 ? ".str2.out" : ".str1.out")+(options.format==SignalOptions::Wiggle ? ".wig" : ".bg");
                const double denominator=i%2 ? unique+multiple : unique;
                const double scale=options.rpm ? 1e6/denominator : 1;
                tracks_[i].write(path,refs,options,scale);
            }));
        }
        for (auto& job : jobs) job.get();
    }
};
} // namespace

void writeSignal(const std::filesystem::path& file,const std::string& prefix,
                 const SignalOptions& options,unsigned threads) {
    Reader reader(file,threads);
    Coverage coverage(options.stranded);
    int current=-1,last_position=-1;
    double unique=0,multiple=0;
    bool include=false;
    while (auto r=reader.next()) {
        if (r->reference<0) continue;
        if (r->reference!=current) {
            if (r->reference<current || std::size_t(r->reference)>=reader.references.size())
                throw std::runtime_error("expected a coordinate-sorted BAM");
            current=r->reference;
            last_position=-1;
            const auto& ref=reader.references[current];
            include=options.reference_prefix=="-" || ref.name.starts_with(options.reference_prefix);
            if (include) coverage.chromosome(current,ref.length);
        }
        if (!include) continue;
        if (r->position<last_position || r->position<0)
            throw std::runtime_error("expected nondecreasing BAM coordinates");
        last_position=r->position;
        coverage.advance(r->position);
        const auto nh=r->integer("NH");
        if (nh && *nh<0) throw std::runtime_error("negative NH in BAM");
        if (nh==0) continue;
        const double weight=1.0/nh.value_or(1);
        // STAR counts NH-tagged records toward the RPM denominator before duplicate and mate
        // filtering. Raw depth defaults to weight one when the NH tag is absent.
        if (options.rpm && nh) {
            if (*nh==1) ++unique;
            else multiple+=weight;
        }
        if (r->flags&0x400) continue;
        const bool second=r->flags&0x80;
        const unsigned strand=options.stranded && (bool(r->flags&0x10)!=second);
        unsigned pos=r->position;
        if (options.mode==SignalOptions::FirstBase) {
            if (second) continue;
            if (!strand) { coverage.add(pos,1,0,weight); continue; }
        }
        if (options.mode==SignalOptions::SecondMate && !second) continue;
        for (unsigned i=0;i<r->operations;++i) {
            const auto op=r->cigar(i),n=op>>4;
            switch (op&15) {
                case 0:
                    if (options.mode!=SignalOptions::FirstBase) coverage.add(pos,n,strand,weight);
                    [[fallthrough]];
                case 2: case 3:
                    if (n>UINT32_MAX-pos) throw std::runtime_error("invalid BAM CIGAR span");
                    pos+=n;
            }
        }
        if (options.mode==SignalOptions::FirstBase && pos>unsigned(r->position))
            coverage.add(pos-1,1,strand,weight);
    }
    coverage.finish(prefix,reader.references,options,threads,unique,multiple);
}

} // namespace krinon::star2711b::bam
