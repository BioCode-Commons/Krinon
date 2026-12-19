#include "processing.hpp"
#include "reader.hpp"
#include "../output/bgzf.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <deque>
#include <fstream>
#include <future>
#include <memory_resource>
#include <stdexcept>
#include <unordered_map>

namespace krinon::star2711b::bam {
namespace {

class Writer {
    std::ofstream out_;
    int level_;
    unsigned depth_;
    std::string buffer_;
    std::deque<std::future<std::string>> jobs_;

    void drain() {
        out_<<jobs_.front().get();
        jobs_.pop_front();
    }
    void dispatch() {
        if (jobs_.size()>=depth_) drain();
        jobs_.emplace_back(std::async(depth_==1 ? std::launch::deferred : std::launch::async,
            [data=std::move(buffer_),level=level_] {
                BgzfEncoder encoder(level);
                std::string result;
                encoder.compress(data,result);
                return result;
            }));
        buffer_.clear();
    }
public:
    Writer(const std::string& file,int level,unsigned threads)
        :level_(level),depth_(std::clamp(threads,1u,24u)) {
        out_.exceptions(std::ios::failbit|std::ios::badbit);
        out_.open(file,std::ios::binary);
    }
    void add(std::string_view raw) {
        while (!raw.empty()) {
            constexpr std::size_t block=32*65280;
            if (buffer_.empty()) buffer_.reserve(block);
            const auto n=std::min(raw.size(),block-buffer_.size());
            buffer_+=raw.substr(0,n);
            raw.remove_prefix(n);
            if (buffer_.size()==block) dispatch();
        }
    }
    void waitForCompression() {
        while (!jobs_.empty()) drain();
    }
    void finish() {
        if (!buffer_.empty()) dispatch();
        waitForCompression();
        out_<<BgzfEncoder::eof();
        out_.close();
    }
};

void extend(std::pmr::string& key,const Record& r) {
    auto append=[&](std::uint32_t n) { key.append(reinterpret_cast<const char*>(&n),sizeof(n)); };
    unsigned begin=0,end=r.operations;
    const auto ls=(r.cigar(0)&15)==4 ? r.cigar(begin++)>>4 : 0;
    const auto rs=(r.cigar(end-1)&15)==4 ? r.cigar(--end)>>4 : 0;
    if (end<=begin) throw std::runtime_error("missing aligned CIGAR operation");
    append(r.position-ls);
    append(r.flags|0x400);
    append(end-begin);
    for (auto i=begin;i<end;++i) {
        auto op=r.cigar(i);
        if (i==begin) op+=ls<<4;
        if (i+1==end) op+=rs<<4;
        append(op);
    }
}

void prefix(std::pmr::string& key,const Record& r,unsigned bases) {
    if (bases>r.length) throw std::runtime_error("--bamRemoveDuplicatesMate2basesN exceeds mate length");
    // A stored reverse-strand sequence ends at the biological 5' end.
    const auto start=(r.flags&16) ? r.length-bases : 0;
    for (unsigned i=start;i<start+bases;++i)
        key+=char((static_cast<unsigned char>(r.sequence[i/2])>>(i%2 ? 0 : 4))&15);
}

struct Winner {
    std::string_view name;
    std::int64_t score;
    std::size_t first,second;
    bool losesTo(const Winner& w) const {
        if (score!=w.score) return score<w.score;
        if (name.size()!=w.name.size()) return name.size()>w.name.size();
        return name>w.name;
    }
};

// Keep record boundaries intact while growing a group. A large chromosome
// can be one group if a missing mate extends its right boundary to UINT32_MAX.
// Never transiently allocate a second contiguous copy of that group.
class GroupBytes {
    static constexpr unsigned bits=23;
    static constexpr std::size_t capacity=1u<<bits;
    std::vector<std::string> pages_;
    std::size_t size_=0;
public:
    bool empty() const { return !size_; }
    std::size_t size() const { return size_; }
    std::size_t append(std::string_view bytes) {
        if (pages_.empty() || (!pages_.back().empty() && pages_.back().size()+bytes.size()>capacity)) {
            pages_.emplace_back();
            pages_.back().reserve(capacity);
        }
        const auto offset=((pages_.size()-1)<<bits)+pages_.back().size();
        pages_.back()+=bytes;
        size_+=bytes.size();
        return offset;
    }
    const char* data(std::size_t pos) const { return pages_[pos>>bits].data()+(pos&(capacity-1)); }
    char& flag(std::size_t pos) { return pages_[pos>>bits][(pos&(capacity-1))+19]; }
    void write(Writer& writer) {
        for (const auto& page:pages_) writer.add(page);
        pages_.resize(1);
        pages_.front().clear();
        size_=0;
    }
};

// Run disjoint parts with the caller handling part zero. Propagate worker
// errors before emitting the group. The serial path creates no threads.
template<class Task>
void parallelParts(unsigned count,Task task) {
    std::vector<std::future<void>> tasks;
    for (unsigned i=1;i<count;++i)
        tasks.emplace_back(std::async(std::launch::async,task,i));
    task(0);
    for (auto& worker:tasks) worker.get();
}

// Process one connected block of overlapping mate spans. Offsets, unlike
// pointers into raw, remain valid while the block grows. Group unique pairs and
// patch their duplicate flag in the original byte stream.
class Group {
    const DuplicateOptions& options_;
    GroupBytes raw_;
    unsigned workers_;
    std::vector<std::size_t> mates_;
    std::int32_t reference_=-1;
    std::uint32_t end_=0;
    bool partial_=false;

    Record at(std::size_t offset) const {
        std::uint32_t n;
        const auto* p=raw_.data(offset);
        std::memcpy(&n,p,4);
        return Record(std::string_view(p,std::size_t{4}+n));
    }
    struct Winners {
        std::pmr::monotonic_buffer_resource arena;
        std::pmr::unordered_map<std::pmr::string,Winner> entries{&arena};
        std::pmr::string key{&arena};
        void consider(const Group& group,std::size_t first,std::size_t second) {
            auto other=group.at(first),r=group.at(second);
            Winner candidate{other.name,0,first,second};
            const auto score=other.integer("AS");
            if (!score) throw std::runtime_error("BAM duplicate marking requires AS tags");
            candidate.score=*score;
            key.clear();
            extend(key,other);
            extend(key,r);
            prefix(key,r,group.options_.mate2_bases);
            auto [best,added]=entries.try_emplace(key,candidate);
            if (!added && best->second.losesTo(candidate)) best->second=candidate;
        }
        void unmark(GroupBytes& raw) const {
            for (const auto& [signature,w] : entries) {
                raw.flag(w.first)&=~4;
                raw.flag(w.second)&=~4;
            }
        }
    };
    void collapseSerial() {
        Winners winners;
        const auto consider=[&](std::size_t first,std::size_t second) {
            winners.consider(*this,first,second);
        };
        if (!partial_) {
            std::unordered_map<std::string_view,std::size_t> waiting;
            for (auto pos : mates_) {
                auto r=at(pos);
                const auto [it,inserted]=waiting.try_emplace(r.name,pos);
                if (inserted) continue;
                const auto old=it->second;
                waiting.erase(it);
                if (!((r.flags^at(old).flags)&128)) { partial_=true; break; }
                if (r.flags&128) consider(old,pos);
                else consider(pos,old);
            }
            if (!waiting.empty()) partial_=true;
        }
        if (partial_) {
            // STAR sorts unique records by name length, name and mate bit,
            // then consumes consecutive pairs. This order also defines its
            // behavior for inputs containing only one end of some fragments.
            winners.entries.clear();
            struct Entry { std::string_view name; std::size_t offset; bool second; };
            std::vector<Entry> order;
            order.reserve(mates_.size());
            for (auto pos : mates_) {
                const auto r=at(pos);
                order.push_back({r.name,pos,bool(r.flags&128)});
            }
            std::sort(order.begin(),order.end(),[](const Entry& a,const Entry& b) {
                if (a.name.size()!=b.name.size()) return a.name.size()<b.name.size();
                if (a.name!=b.name) return a.name<b.name;
                if (a.second!=b.second) return a.second<b.second;
                return a.offset<b.offset;
            });
            for (std::size_t i=1;i<order.size();i+=2)
                consider(order[i-1].offset,order[i].offset);
        }
        winners.unmark(raw_);
    }

    // Compare a short, order-preserving prefix inline. The suffix comparison
    // remains exact for long names. Skip only a verified common prefix.
    struct Ordered {
        std::array<unsigned char,16> key{};
        std::size_t offset;
    };
    void orderByName(unsigned parts) {
        std::vector<Ordered> order(mates_.size());
        const auto first=at(mates_.front()).name;
        std::size_t common=first.size();
        for (auto off:mates_) {
            if (!common) break;
            const auto* p=raw_.data(off);
            common=std::min(common,std::size_t(static_cast<unsigned char>(p[12])-1));
            if (std::memcmp(first.data(),p+36,common))
                common=std::mismatch(first.begin(),first.begin()+common,p+36).first-first.begin();
        }
        auto less=[&](const Ordered& a,const Ordered& b) {
            const auto diff=std::memcmp(a.key.data(),b.key.data(),a.key.size());
            if (diff) return diff<0;
            if (a.key[0]>common+14) {
                const auto x=at(a.offset),y=at(b.offset);
                const auto tail=x.name.substr(common+14).compare(y.name.substr(common+14));
                if (tail) return tail<0;
                if ((x.flags^y.flags)&128) return !(x.flags&128);
            }
            return a.offset<b.offset;
        };
        auto boundary=[&](unsigned i){return order.size()*i/parts;};
        parallelParts(parts,[&](unsigned part) {
            const auto lo=boundary(part),hi=boundary(part+1);
            for (auto i=lo;i<hi;++i) {
                const auto off=mates_[i];
                const auto* p=raw_.data(off);
                auto& entry=order[i];
                entry.offset=off;
                entry.key[0]=static_cast<unsigned char>(p[12])-1;
                const auto n=entry.key[0]-common;
                std::memcpy(entry.key.data()+1,p+36+common,std::min<std::size_t>(14,n));
                if (n<=14) entry.key[15]=p[18]&128;
            }
            std::sort(order.begin()+lo,order.begin()+hi,less);
        });
        for (unsigned step=1;step<parts;step*=2) {
            parallelParts((parts+2*step-1)/(2*step),[&](unsigned part) {
                const auto start=2*step*part;
                if (start+step>=parts) return;
                std::inplace_merge(order.begin()+boundary(start),order.begin()+boundary(start+step),
                    order.begin()+boundary(std::min(parts,start+2*step)),less);
            });
        }
        for (std::size_t i=0;i<order.size();++i) mates_[i]=order[i].offset;
    }

    void collapseParallel(unsigned parts) {
        // STAR pairs consecutive entries in the *global* name order even
        // when a record has no mate. Partition only after pairing. Equal
        // signatures have identical first unclipped starts, so one worker
        // owns all competing pairs and each byte is changed by at most one.
        orderByName(parts);
        const auto pairs=mates_.size()/2;
        using Buckets=std::vector<std::vector<std::size_t>>;
        std::vector<Buckets> partitions(parts,Buckets(parts));
        parallelParts(parts,[&](unsigned part) {
            auto& buckets=partitions[part];
            const auto hi=pairs*(part+1)/parts;
            for (std::size_t i=pairs*part/parts;i<hi;++i) {
                const auto r=at(mates_[2*i]);
                const auto left=(r.cigar(0)&15)==4 ? r.cigar(0)>>4 : 0;
                const auto start=std::uint32_t(r.position)-left;
                buckets[start%parts].push_back(i);
            }
        });
        parallelParts(parts,[&](unsigned part) {
            Winners winners;
            std::size_t count=0;
            for (const auto& p:partitions) count+=p[part].size();
            winners.entries.reserve(count);
            for (const auto& p:partitions)
                for (auto i:p[part])
                    winners.consider(*this,mates_[2*i],mates_[2*i+1]);
            winners.unmark(raw_);
        });
    }
public:
    Group(const DuplicateOptions& options,unsigned workers) :options_(options),workers_(workers) {}
    void flush(Writer& writer) {
        if (raw_.empty()) return;
        const auto parts=std::min<std::size_t>(workers_,mates_.size()/8192);
        if (parts<2) collapseSerial();
        else {
            // Large groups sort, then compress. Use the same thread budget
            // in both phases instead of permanently reserving idle encoders.
            writer.waitForCompression();
            collapseParallel(parts);
        }
        raw_.write(writer);
        mates_.clear();
        end_=0;
        partial_=false;
    }
    void append(const Record& r,Writer& writer) {
        if (r.reference!=reference_ || (end_ && std::uint32_t(r.position)>end_)) flush(writer);
        reference_=r.reference;
        auto nh=r.integer("NH");
        if (!nh) throw std::runtime_error("BAM duplicate marking requires NH tags");
        const bool eligible=*nh==1 && !(r.flags&4) && r.reference>=0 && r.operations;
        if (eligible && !(r.flags&1)) throw std::runtime_error("duplicate marking needs paired-end BAM");
        if (eligible) {
            if (r.flags&8) partial_=true;
            if (std::uint32_t(r.mate_position)>std::uint32_t(r.position))
                end_=std::max(end_,std::uint32_t(r.mate_position));
        }
        if (!eligible && raw_.empty() && !(*nh>1 && options_.mark_multiple)) {
            writer.add(r.bytes);
            return;
        }
        if (raw_.size()+r.bytes.size()>(options_.limit ? options_.limit : 16000000000ull))
            throw std::runtime_error("overlapping BAM group exceeds --limitBAMsortRAM");
        const auto pos=raw_.append(r.bytes);
        if (eligible) mates_.push_back(pos);
        if (eligible || (*nh>1 && options_.mark_multiple)) raw_.flag(pos)|=4;
        if (!eligible && mates_.empty()) flush(writer);
    }
};
} // namespace

void markDuplicates(const std::filesystem::path& file,const std::string& prefix,
                    const DuplicateOptions& options,unsigned threads) {
    const auto path=prefix+"Processed.out.bam";
    if (std::filesystem::exists(path) && std::filesystem::equivalent(file,path))
        throw std::invalid_argument("BAM input and output must differ");
    const auto decoding=std::clamp(threads/3,1u,9u);
    const auto available=threads>decoding ? threads-decoding : 1u;
    Reader in(file,decoding);
    Writer out(path,options.compression,std::max(1u,available-1));
    out.add(in.header);
    Group group(options,std::min(available,24u));
    int current=-1,position=-1;
    while (auto r=in.next()) {
        if (r->reference>=0) {
            if (r->reference<current || (r->reference==current && r->position<position) ||
                std::size_t(r->reference)>=in.references.size())
                throw std::runtime_error("duplicate marking requires a coordinate-sorted BAM");
            current=r->reference;
            position=r->position;
        }
        group.append(*r,out);
    }
    group.flush(out);
    out.finish();
}

} // namespace krinon::star2711b::bam
