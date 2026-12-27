#include "complex.hpp"

#include <algorithm>
#include <charconv>
#include <fstream>
#include <stdexcept>

namespace krinon::star2711b::solo {

ComplexBarcodes::Position::Position(std::string_view spec,bool adapter) {
    const auto invalid=[] { return std::invalid_argument("invalid complex barcode position"); };
    for (unsigned i=0;i<4;++i) {
        const auto split=spec.find('_');
        const auto s=spec.substr(0,split);
        auto [end,ec]=std::from_chars(s.data(),s.data()+s.size(),p[i]);
        if (ec!=std::errc{} || end!=s.data()+s.size() || (split==spec.npos)!=(i==3)) throw invalid();
        if (!(i%2) && (p[i]<0 || p[i]>(adapter ? 3 : 1))) throw invalid();
        if (i<3) spec.remove_prefix(split+1);
    }
}

std::optional<std::pair<std::size_t,std::size_t>> ComplexBarcodes::Position::range(
        std::size_t length,std::size_t start,std::size_t adapter) const {
    const std::array<std::int64_t,4> anchor{0,std::int64_t(length)-1,std::int64_t(start),
                                            std::int64_t(start+adapter)-1};
    const auto left=anchor[p[0]]+p[1],right=anchor[p[2]]+p[3];
    if (left<0 || right<left || right>std::int64_t(length) || left>=std::int64_t(length)) return {};
    return std::pair{std::size_t(left),std::min(length,std::size_t(right+1))-left};
}

ComplexBarcodes::Part::Part(Position pos,const std::filesystem::path& file) : position(pos) {
    std::ifstream in(file);
    if (!in) throw std::runtime_error("cannot open barcode whitelist "+file.string());
    std::string seq;
    while (in>>seq) {
        if (seq.size()>=index.size()) throw std::runtime_error("barcode segment exceeds 31 bases");
        std::uint64_t code;
        if (packBarcode(seq,code)!=-1) continue;
        for (std::size_t k=0;k<seq.size();++k) seq[k]="ACGT"[(code>>(2*(seq.size()-k-1)))&3];
        labels.push_back(seq);
    }
    if (in.bad() || labels.empty() || labels.size()>=UINT32_MAX)
        throw std::runtime_error("invalid complex barcode whitelist "+file.string());
    std::sort(labels.begin(),labels.end(),[](const auto& a,const auto& b){
        return a.size()==b.size() ? a<b : a.size()<b.size();
    });
    labels.erase(std::unique(labels.begin(),labels.end()),labels.end());
    for (unsigned i=0;i<labels.size();++i) {
        std::uint64_t code;
        packBarcode(labels[i],code);
        index[labels[i].size()].emplace(code,i);
    }
}

ComplexBarcodes::ComplexBarcodes(const SoloOptions& opt)
    : opt_(opt),umi_(opt.umi_position,!opt.adapter.empty()) {
    parts_.reserve(opt.cb_positions.size());
    for (std::size_t i=0;i<opt.cb_positions.size();++i) {
        auto& part=parts_.emplace_back(Position(opt.cb_positions[i],!opt.adapter.empty()),opt.whitelist_parts[i]);
        if (size_>UINT32_MAX/part.labels.size()) throw std::length_error("too many barcode combinations");
        size_*=part.labels.size();
    }
    if (opt.match==BarcodeMatch::Single) seen_.resize(size_);
}

std::string ComplexBarcodes::label(std::uint64_t cell) const {
    std::string result;
    for (const auto& part : parts_) {
        if (!result.empty()) result+='_';
        result+=part.labels[cell%part.labels.size()];
        cell/=part.labels.size();
    }
    return result;
}

std::optional<std::size_t> ComplexBarcodes::adapterStart(std::string_view read) const {
    const auto& adapter=opt_.adapter;
    if (adapter.empty()) return 0;
    if (adapter.size()>read.size()) return {};
    if (adapter.find('N')==adapter.npos) {
        auto pos=read.find(adapter);
        if (pos!=read.npos) return pos;
        if (!opt_.adapter_mismatches) return {};
    }
    std::optional<std::size_t> start;
    auto best=std::size_t(opt_.adapter_mismatches)+1;
    for (std::size_t k=0;k<=read.size()-adapter.size();++k) {
        std::size_t n=0;
        for (std::size_t j=0;j<adapter.size() && n<best;++j)
            n+=adapter[j]!='N' && adapter[j]!=read[k+j];
        if (n<best) { start=k; best=n; }
        if (!best) break;
    }
    return start;
}

// Look for a unique nearest neighbor. Enumerate edits on demand after an exact lookup fails so the
// whitelist stores just the original sequences.
Match ComplexBarcodes::Part::lookup(std::string_view bases,BarcodeMatch mode) const {
    if (bases.size()>=index.size() || index[bases.size()].empty()) return {.status=NoCb};
    const auto& ids=index[bases.size()];
    std::uint64_t code;
    const auto unknown=packBarcode(bases,code);
    if (unknown==-2 || (unknown>=0 && mode==BarcodeMatch::EditTwo)) return {.status=Ncb};
    if (unknown<0) {
        if (auto it=ids.find(code);it!=ids.end()) return {it->second,0,Exact};
    }
    if (mode==BarcodeMatch::Exact) return {};
    std::uint32_t found=UINT32_MAX;
    bool tied=false;
    const auto probe=[&](std::uint64_t x) {
        auto it=ids.find(x);
        if (it==ids.end()) return;
        if (found!=UINT32_MAX && found!=it->second) tied=true;
        found=it->second;
    };
    const auto bits=2*bases.size();
    for (unsigned i=0;i<bits && !tied;i+=2) {
        if (unknown>=0 && i+2*unsigned(unknown)+2!=bits) continue;
        for (std::uint64_t d=unknown>=0 ? 0 : 1;d<4;++d) probe(code^(d<<i));
    }
    if (tied) return {.status=mode==BarcodeMatch::EditTwo ? NoMatch : TooManyMatches};
    if (found!=UINT32_MAX) return {found,0,Single};
    if (mode!=BarcodeMatch::EditTwo) return {};
    for (unsigned i=0;i<bits && !tied;i+=2) {
        for (unsigned j=0;j<i && !tied;j+=2)
            for (std::uint64_t d=1;d<4;++d)
                for (std::uint64_t e=1;e<4;++e) probe(code^(d<<i)^(e<<j));
        const auto mask=(std::uint64_t{1}<<i)-1;
        const auto shorter=(code&mask)|((code>>2)&~mask);
        for (unsigned j=0;j<bits && !tied;j+=2) {
            const auto low=(std::uint64_t{1}<<j)-1;
            const auto gap=(shorter&low)|((shorter&~low)<<2);
            for (std::uint64_t d=0;d<4;++d) probe(gap|(d<<j));
        }
    }
    return tied || found==UINT32_MAX ? Match{} : Match{found,0,Single};
}

Match ComplexBarcodes::extract(const BarcodeRead& read,BarcodeParts* tags,bool count) {
    const std::string_view seq=read.sequence,qual=read.quality;
    Match m;
    m.q30=std::count_if(qual.begin(),qual.end(),[cut=opt_.quality_base+30](unsigned char q){return q>=cut;});
    const auto start=adapterStart(seq);
    if (!start) { m.status=NoAdapter; return m; }
    const auto range=umi_.range(seq.size(),*start,opt_.adapter.size());
    if (!range) { m.status=NoUmi; return m; }
    const auto [pos,n]=*range;
    const auto umi=seq.substr(pos,n);
    if (tags) { tags->umi=umi; tags->umi_quality=qual.substr(pos,n); }
    if (n>16) throw std::runtime_error("complex UMI exceeds 16 bases");
    auto expected=length_.load(std::memory_order_relaxed);
    if (!expected) length_.compare_exchange_strong(expected,n,std::memory_order_relaxed);
    if (expected && expected!=n)
        throw std::runtime_error("complex UMI lengths differ across reads");
    std::uint64_t code;
    // STAR initializes complex homopolymer codes before the UMI length
    // is determined, so only the all-A code is rejected in this mode.
    m.status=packBarcode(umi,code)!=-1 ? Numi : !code ? Homopolymer : Exact;
    m.umi=code;
    std::uint64_t stride=1;
    for (const auto& part : parts_) {
        const auto region=part.position.range(seq.size(),*start,opt_.adapter.size());
        const auto [left,len]=region.value_or(std::pair<std::size_t,std::size_t>{});
        const auto bases=seq.substr(left,len);
        if (tags) {
            if (&part!=parts_.data()) { tags->cb+='_'; tags->quality+='_'; }
            tags->cb+=bases;
            tags->quality+=qual.substr(left,len);
        }
        if (m.status<Exact) continue;
        const auto found=part.lookup(bases,opt_.match);
        // In EditDist_2 STAR reports the status of the last matched segment.
        if (found.status<Exact || opt_.match==BarcodeMatch::EditTwo) m.status=found.status;
        else if (found.status==Single) m.status=m.status==Single ? TooManyMismatch : Single;
        m.cell+=stride*found.cell;
        stride*=part.labels.size();
    }
    if (count && m.status==Exact && !seen_.empty())
        std::atomic_ref(seen_[m.cell]).store(1,std::memory_order_relaxed);
    return m;
}

} // namespace krinon::star2711b::solo
