#include "complex.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace krinon::star2711b::solo {
// Return the unknown base's position, -1 for zero unknown bases, or -2 for two or more.
int packBarcode(std::string_view bases,std::uint64_t& value) {
    int unknown=-1;
    value=0;
    for (unsigned i=0;i<bases.size();++i) {
        value<<=2;
        switch (bases[i]) {
        case 'A': case 'a': break;
        case 'C': case 'c': value|=1; break;
        case 'G': case 'g': value|=2; break;
        case 'T': case 't': value|=3; break;
        default:
            if (unknown>=0) return -2;
            unknown=int(i);
        }
    }
    return unknown;
}
Barcodes::~Barcodes()=default;

std::size_t Barcodes::size() const {
    if (complex_) return complex_->size();
    return opt_.smart ? opt_.group_names.size() : list_.size();
}
unsigned Barcodes::umiLength() const {
    return complex_ ? complex_->umiLength() : opt_.umi_len;
}

Barcodes::Barcodes(const SoloOptions& opt) : opt_(opt),
    pseudo_(opt.match==BarcodeMatch::Pseudocount || opt.match==BarcodeMatch::PseudocountN) {
    if (opt.complex) {
        complex_=std::make_unique<ComplexBarcodes>(opt);
        return;
    }
    if (opt.smart || opt.whitelist=="None") return;
    std::ifstream in(opt.whitelist);
    if (!in) throw std::runtime_error("cannot open barcode whitelist "+opt.whitelist.string());
    std::string s;
    while (in>>s) {
        std::uint64_t value;
        if (s.size()!=opt.cb_len || packBarcode(s,value)!=-1)
            throw std::runtime_error("invalid barcode in whitelist: "+s);
        list_.push_back(value);
    }
    std::sort(list_.begin(),list_.end());
    list_.erase(std::unique(list_.begin(),list_.end()),list_.end());
    if (in.bad() || list_.empty() || list_.size()>=UINT32_MAX)
        throw std::runtime_error("invalid barcode whitelist");
    lookup_.reserve(list_.size());
    for (unsigned i=0;i<list_.size();++i) lookup_.emplace(list_[i],i);
    counts_.assign(list_.size(),pseudo_ ? 1 : 0);
}

std::string Barcodes::label(std::uint64_t cell) const {
    if (complex_) return complex_->label(cell);
    if (opt_.smart) return opt_.group_names.at(cell);
    if (opt_.string_labels) return opt_.string_labels->at(cell);
    auto code=known() ? list_.at(cell) : cell;
    std::string label(opt_.cb_len,'A');
    for (auto i=opt_.cb_len;i--;) {
        label[i]="ACGT"[code&3];
        code>>=2;
    }
    return label;
}

Match Barcodes::match(std::string_view cb,std::string_view quality,bool final) const {
    std::uint64_t code;
    const int unknown=packBarcode(cb,code);
    if (unknown==-2 || (!known() && unknown>=0)) return {.status=Ncb};
    if (!known()) return {code,0,Exact};
    if (unknown==-1) {
        auto it=lookup_.find(code);
        if (it!=lookup_.end()) return {it->second,0,Exact};
    }
    if (opt_.match==BarcodeMatch::Exact) return {.status=NoMatch};
    unsigned n=0,index=0;
    float best=0,sum=0;
    for (unsigned i=0;i<cb.size();++i) {
        const auto pos=cb.size()-1-i;
        if (unknown>=0 && unsigned(unknown)!=pos) continue;
        for (std::uint64_t d=unknown<0 ? 1 : 0;d<4;++d) {
            const auto it=lookup_.find(code^(d<<(2*i)));
            if (it==lookup_.end()) continue;
            if (++n>1 && (opt_.match==BarcodeMatch::Single ||
                (unknown>=0 && opt_.match!=BarcodeMatch::PseudocountN))) return {.status=TooManyMatches};
            if (!final) {
                if (n>1 && !opt_.match_tag) return {.status=Multiple};
                index=it->second;
            } else {
                const int q=std::min(33,int(quality[pos])-33);
                const float p=counts_[it->second]*std::pow(10.0,-q/10.0);
                sum+=p;
                if (p>best) { index=it->second; best=p; }
            }
        }
    }
    if (!n) return {.status=NoMatch};
    if (final && (sum==0 || best<0.975*sum)) return {.status=TooManyMatches};
    return {index,0,n>1 ? Multiple : Single,0,n};
}

Match Barcodes::extract(const BarcodeRead& read,BarcodeParts* parts,bool count) {
    if (complex_) return complex_->extract(read,parts,count);
    if (opt_.string_labels) {
        const auto split=read.sequence.size()-opt_.umi_len;
        std::string_view bases=read.sequence;
        const auto umi=bases.substr(split);
        if (parts) {
            parts->cb=bases.substr(0,split);
            parts->umi=umi;
            parts->quality=read.quality.substr(0,split);
            parts->umi_quality=read.quality.substr(split);
        }
        std::uint64_t code;
        if (packBarcode(umi,code)!=-1) return {.status=Numi};
        if (((code^(code>>2)) & ((std::uint64_t{1}<<(2*(opt_.umi_len-1)))-1))==0)
            return {.status=Homopolymer};
        return {read.label,std::uint32_t(code),Exact};
    }
    if (opt_.read_length && read.sequence.size()!=opt_.read_length)
        throw std::runtime_error("barcode FASTQ length differs from --soloBarcodeReadLength");
    const auto end=std::max(opt_.cb_start+opt_.cb_len,opt_.umi_start+opt_.umi_len)-1;
    if (read.sequence.size()<end) {
        auto padded=read;
        padded.sequence.resize(end,'N');
        padded.quality.resize(end,'H');
        return extract(padded,parts,count);
    }
    const std::string_view bases=read.sequence, quality=read.quality;
    const auto cb=bases.substr(opt_.cb_start-1,opt_.cb_len), umi=bases.substr(opt_.umi_start-1,opt_.umi_len);
    const auto cq=quality.substr(opt_.cb_start-1,opt_.cb_len), uq=quality.substr(opt_.umi_start-1,opt_.umi_len);
    if (parts) {
        parts->cb=cb;
        parts->umi=umi;
        parts->quality=cq;
        parts->umi_quality=uq;
    }
    const auto high=[cut=opt_.quality_base+30](unsigned char q){return q>=cut;};
    Match m;
    std::uint64_t packed;
    if (!count) return {};
    if (opt_.tag_only) return match(cb,cq,false);
    if (packBarcode(umi,packed)!=-1) m.status=Numi;
    else if (((packed^(packed>>2)) & ((std::uint64_t{1}<<(2*(opt_.umi_len-1)))-1))==0) m.status=Homopolymer;
    else {
        m=match(cb,cq,false);
        m.umi=packed;
        if (known() && m.status==Exact)
            std::atomic_ref(counts_[m.cell]).fetch_add(1,std::memory_order_relaxed);
    }
    m.q30=std::count_if(cq.begin(),cq.end(),high)+std::count_if(uq.begin(),uq.end(),high);
    return m;
}

bool Barcodes::accept(std::uint64_t cell) const {
    if (complex_) return complex_->accept(cell);
    return opt_.smart || !known() || counts_[cell]!=0;
}

std::uint64_t Barcodes::resolve(std::string_view cb,std::string_view quality) const {
    const auto result=match(cb,quality,true);
    return result.status==Multiple ? result.cell : UINT64_MAX;
}

} // namespace krinon::star2711b::solo
