#include "alignment_input.hpp"

#include "../bam/reader.hpp"
#include "lines.hpp"
#include "record.hpp"

#include <atomic>
#include <charconv>
#include <unordered_map>

namespace krinon::star2711b {
namespace {

struct InputMate {
    RawMate raw;
    unsigned flags=0;
    void orient() {
        if (raw.sequence.empty() || raw.sequence=="*") throw std::runtime_error("SAM input needs read sequence");
        auto& q=*raw.quality;
        if (q=="*" && raw.sequence.size()>1) q.assign(raw.sequence.size(),'I');
        if (q.size()!=raw.sequence.size()) throw std::runtime_error("SAM quality length differs from sequence");
        if (flags&16) {
            std::reverse(q.begin(),q.end());
            std::reverse(raw.sequence.begin(),raw.sequence.end());
            for (auto& c : raw.sequence) {
                switch (c) {
                    case 'A': case 'a': c='T'; break;
                    case 'C': case 'c': c='G'; break;
                    case 'G': case 'g': c='C'; break;
                    case 'T': case 't': c='A'; break;
                    default: c='N';
                }
            }
        }
    }
    void parse(std::string_view text) {
        const auto field=[&] {
            const auto pos=text.find('\t');
            auto item=text.substr(0,pos);
            if (item.empty()) throw std::runtime_error("empty or missing SAM field");
            text.remove_prefix(item.size()+(pos!=text.npos));
            return item;
        };
        raw.header="@";
        raw.header+=field();
        const auto flag=field();
        auto [p,e]=std::from_chars(flag.data(),flag.data()+flag.size(),flags);
        if (e!=std::errc{} || p!=flag.end() || flags>65535) throw std::runtime_error("invalid SAM flag");
        for (unsigned i=0;i<7;++i) field();
        raw.sequence=field();
        raw.quality.emplace(field());
        raw.header_extra=text;
        orient();
    }
    void parse(const bam::Record& r,bool tags) {
        flags=r.flags;
        raw.header="@";
        raw.header+=r.name;
        raw.sequence.resize(r.length);
        auto& q=raw.quality.emplace(r.length,'I');
        const bool missing=r.length && static_cast<unsigned char>(r.qualities[0])==255;
        for (unsigned i=0;i<r.length;++i) {
            const unsigned code=static_cast<unsigned char>(r.sequence[i/2]);
            raw.sequence[i]="=ACMGRSVTWYHKDBN"[(code>>(i%2 ? 0 : 4))&15];
            if (!missing) {
                const auto score=static_cast<unsigned char>(r.qualities[i]);
                if (score>93) throw std::runtime_error("invalid BAM quality");
                q[i]=char(score+33);
            }
        }
        if (tags) raw.header_extra=r.samTags();
        orient();
    }
};

BarcodeRead extract(std::string_view tags,const AlignmentInput& opt,const BarcodeInput& barcode,
                    std::unordered_map<std::string,std::uint32_t>& labels) {
    std::size_t split=0;
    const auto collect=[&](const std::vector<std::string>& names,std::size_t* first_length=nullptr) {
        std::string result;
        for (const auto& name : names) {
            auto rest=tags;
            for (;;) {
                const auto pos=rest.find('\t');
                const auto tag=rest.substr(0,pos);
                if (tag.size()>=5 && tag.substr(0,2)==name && tag.substr(2,3)==":Z:") {
                    result+=tag.substr(5);
                    if (first_length) { *first_length=result.size(); first_length=nullptr; }
                    break;
                }
                if (pos==rest.npos) throw std::runtime_error("missing SAM barcode tag "+name);
                rest.remove_prefix(pos+1);
            }
        }
        return result;
    };
    BarcodeRead read;
    read.sequence=collect(opt.sequence,&split);
    if (auto* names=barcode.string_labels.get()) {
        if (!split || read.sequence.size()-split!=barcode.umi_length)
            throw std::runtime_error("empty String barcode or UMI length differs from --soloUMIlen");
        // Alignment input is serialized by the scheduler. No shared hash
        // table or per-read mutex is needed on the counting side.
        auto [it,added]=labels.try_emplace(read.sequence.substr(0,split),labels.size());
        if (added) names->push_back(it->first);
        read.label=it->second;
    }
    if (opt.quality.empty()) read.quality.assign(read.sequence.size(),'H');
    else read.quality=collect(opt.quality);
    if (read.sequence.size()!=read.quality.size()) throw std::runtime_error("SAM barcode quality length mismatch");
    return read;
}

class Source final : public IReadSource {
    InputSpec spec_;
    std::uint64_t ordinal_=0,batch_=0,limit_;
    unsigned group_=0,threads_=1;
    std::stop_source stop_;
    std::unique_ptr<Lines> text_;
    std::unique_ptr<bam::Reader> binary_;
    std::string line_;
    std::unordered_map<std::string,std::uint32_t> labels_;

    bool load(InputMate& mate) {
        if (binary_) {
            auto r=binary_->next();
            if (!r) return false;
            mate.parse(*r,spec_.alignment.capture_tags || !spec_.alignment.sequence.empty());
            return true;
        }
        while (text_->line(line_)) {
            if (line_.empty() || line_.front()=='@') continue;
            mate.parse(line_);
            return true;
        }
        return false;
    }
    bool fragment(ReadBatch& batch) {
        InputMate one,two;
        if (!load(one)) return false;
        if (spec_.layout==Layout::PE) {
            if (!load(two) || one.raw.header!=two.raw.header)
                throw std::runtime_error("paired SAM lines must be consecutive with matching names");
            if (one.flags&128) std::swap(one,two);
            if ((one.flags&192)!=64 || (two.flags&192)!=128)
                throw std::runtime_error("inconsistent SAM mate flags");
        }
        auto& f=batch.fragments.emplace_back();
        f.id={group_,ordinal_++};
        f.layout=spec_.layout;
        f.format=FastxFormat::Fastq;
        f.legacy_read_filter=(one.flags&0x800) ? 'Y' : 'N';
        if (f.legacy_read_filter=='Y') one.raw.header+=" 1:Y:";
        f.mates[0]=std::move(one.raw);
        if (spec_.layout==Layout::PE) f.mates[1]=std::move(two.raw);
        const bool barcode=!spec_.alignment.sequence.empty();
        if (barcode) batch.barcodes.reads.push_back(extract(f.mates[0]->header_extra,spec_.alignment,spec_.barcode,labels_));
        if (spec_.capture_originals) batch.originals.reads.emplace_back();
        prepareRecord(batch,f,spec_.separators,spec_.capture_originals,barcode,spec_.quality_shift,spec_.barcode);
        if (spec_.alignment.capture_tags) {
            auto& tags=batch.originals.tags.emplace_back();
            for (unsigned m=0;m<2;++m) if (f.mates[m]) tags[m]=std::move(f.mates[m]->header_extra);
        }
        return true;
    }
public:
    explicit Source(const InputSpec& spec):spec_(spec),limit_(spec.readMapNumber.value_or(UINT64_MAX)) {}
    Status prepareParallel(std::uint64_t,std::uint32_t threads,std::uint64_t limit) override {
        threads_=threads;
        limit_=std::min(limit_,limit);
        return std::monostate{};
    }
    Result<std::optional<ReadBatch>> next(std::uint64_t) override {
        try {
            while (!stop_.stop_requested() && group_<spec_.groups.size() && ordinal_<limit_) {
                if (!text_ && !binary_) {
                    const auto& path=spec_.groups[group_].mate_paths[0];
                    if (spec_.alignment.binary || (path.extension()==".bam" && spec_.readFilesCommand.empty()))
                        binary_=std::make_unique<bam::Reader>(path=="-" ? "/dev/stdin" : path,threads_);
                    else text_=std::make_unique<Lines>(path,spec_.readFilesCommand,stop_.get_token());
                }
                ReadBatch batch{BatchId{batch_},{}};
                batch.barcodes.first=batch.originals.first=ordinal_;
                batch.fragments.reserve(1024);
                while (batch.fragments.size()<1024 && ordinal_<limit_ && !stop_.stop_requested()) {
                    if (!fragment(batch)) {
                        text_.reset();
                        binary_.reset();
                        ++group_;
                        break;
                    }
                }
                if (!batch.fragments.empty()) {
                    ++batch_;
                    return std::optional<ReadBatch>{std::move(batch)};
                }
            }
            return std::optional<ReadBatch>{};
        } catch (const std::exception& e) {
            return Failure{ErrorKind::Input,Stage::Input,{},1,e.what()};
        }
    }
    void cancel() noexcept override { stop_.request_stop(); }
};

} // namespace

Result<std::unique_ptr<IReadSource>> openAlignmentInput(const InputSpec& spec) {
    return std::unique_ptr<IReadSource>(std::make_unique<Source>(spec));
}

} // namespace krinon::star2711b
