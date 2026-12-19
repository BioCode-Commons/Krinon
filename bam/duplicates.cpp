#include "processing.hpp"
#include "reader.hpp"
#include "../output/bgzf.hpp"

#include <algorithm>
#include <cstring>
#include <deque>
#include <fstream>
#include <future>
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
        :level_(level),depth_(std::clamp(threads,1u,12u)) {
        out_.exceptions(std::ios::failbit|std::ios::badbit);
        out_.open(file,std::ios::binary);
    }
    void add(std::string_view raw) {
        while (!raw.empty()) {
            constexpr std::size_t block=32*65280;
            const auto n=std::min(raw.size(),block-buffer_.size());
            buffer_+=raw.substr(0,n);
            raw.remove_prefix(n);
            if (buffer_.size()==block) dispatch();
        }
    }
    void finish() {
        if (!buffer_.empty()) dispatch();
        while (!jobs_.empty()) drain();
        out_<<BgzfEncoder::eof();
        out_.close();
    }
};

void extend(std::string& key,const Record& r) {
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

void prefix(std::string& key,const Record& r,unsigned bases) {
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

// Process one connected block of overlapping mate spans. Offsets, unlike
// pointers into raw, remain valid while the block grows. Group unique pairs and
// patch their duplicate flag in the original byte stream.
class Group {
    const DuplicateOptions& options_;
    std::string raw_;
    std::vector<std::size_t> mates_;
    std::int32_t reference_=-1;
    std::uint32_t end_=0;
    bool partial_=false;

    Record at(std::size_t offset) const {
        std::uint32_t n;
        std::memcpy(&n,raw_.data()+offset,4);
        return Record(std::string_view(raw_).substr(offset,4+n));
    }
    void collapse() {
        std::unordered_map<std::string,Winner> winners;
        std::string key;
        const auto consider=[&](std::size_t first,std::size_t second) {
            auto other=at(first),r=at(second);
            Winner candidate{other.name,0,first,second};
            const auto score=other.integer("AS");
            if (!score) throw std::runtime_error("BAM duplicate marking requires AS tags");
            candidate.score=*score;
            key.clear();
            extend(key,other);
            extend(key,r);
            prefix(key,r,options_.mate2_bases);
            auto [best,added]=winners.try_emplace(key,candidate);
            if (!added && best->second.losesTo(candidate)) best->second=candidate;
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
            winners.clear();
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
        for (const auto& [signature,w] : winners) {
            raw_[w.first+19]&=~4;
            raw_[w.second+19]&=~4;
        }
    }
public:
    explicit Group(const DuplicateOptions& options) :options_(options) {}
    void flush(Writer& writer) {
        if (raw_.empty()) return;
        collapse();
        writer.add(raw_);
        raw_.clear();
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
            mates_.push_back(raw_.size());
        }
        if (!eligible && raw_.empty() && !(*nh>1 && options_.mark_multiple)) {
            writer.add(r.bytes);
            return;
        }
        if (raw_.size()+r.bytes.size()>(options_.limit ? options_.limit : 16000000000ull))
            throw std::runtime_error("overlapping BAM group exceeds --limitBAMsortRAM");
        const auto pos=raw_.size();
        raw_+=r.bytes;
        if (eligible || (*nh>1 && options_.mark_multiple)) raw_[pos+19]|=4;
        if (!eligible && mates_.empty()) flush(writer);
    }
};
} // namespace

void markDuplicates(const std::filesystem::path& file,const std::string& prefix,
                    const DuplicateOptions& options,unsigned threads) {
    const auto path=prefix+"Processed.out.bam";
    if (std::filesystem::exists(path) && std::filesystem::equivalent(file,path))
        throw std::invalid_argument("BAM input and output must differ");
    const unsigned decoding=std::max(1u,threads/3);
    Reader in(file,decoding);
    Writer out(path,options.compression,threads-decoding+1);
    out.add(in.header);
    Group group(options);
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
