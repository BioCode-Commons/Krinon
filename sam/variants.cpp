#include "variants.hpp"

#include <algorithm>
#include <charconv>
#include <fstream>
#include <stdexcept>

namespace krinon::star2711b {
namespace {
char nucleotide(char c) {
    switch (c) {
    case 'A': case 'a': return 'A';
    case 'C': case 'c': return 'C';
    case 'G': case 'g': return 'G';
    case 'T': case 't': return 'T';
    default: return 'N';
    }
}
char complement(char c) {
    switch (c) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    default: return 'A';
    }
}
std::string_view field(std::string_view& line) {
    auto begin=line.find_first_not_of(" \t\r");
    if (begin==line.npos) { line={}; return {}; }
    line.remove_prefix(begin);
    auto s=line.substr(0,line.find_first_of(" \t\r"));
    line.remove_prefix(s.size());
    return s;
}
} // namespace

VariantIndex::VariantIndex(const std::filesystem::path& path,const ReferenceMetadata& ref,bool hetero) {
    for (const auto& c : ref.chromosomes) index_[c.name].length=c.length;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open --varVCFfile "+path.string());
    std::size_t total=0;
    std::string line;
    while (std::getline(in,line)) {
        std::string_view row=line;
        const auto chrom=field(row);
        if (chrom.empty() || chrom.front()=='#') continue;
        const auto it=index_.find(std::string(chrom));
        if (it==index_.end()) continue;
        const auto number=field(row);
        if (number.empty()) throw std::runtime_error("missing VCF position on "+it->first);
        std::uint32_t pos=0;
        auto [end,error]=std::from_chars(number.data(),number.data()+number.size(),pos);
        if (error!=std::errc{} || end!=number.data()+number.size() || !pos || pos>it->second.length)
            throw std::runtime_error("invalid VCF position on "+it->first);
        field(row); // ID
        const auto reference=field(row),alt=field(row);
        if (reference.size()!=1 || alt.empty() || !(alt.size()%2)) continue;
        for (int i=0;i<4;++i) field(row); // QUAL, FILTER, INFO, FORMAT
        auto genotype=field(row);
        genotype=genotype.substr(0,genotype.find(':'));
        if (genotype.size()!=3 || (genotype[1]!='/' && genotype[1]!='|') ||
            (hetero && genotype[0]==genotype[2])) continue;
        bool snv=true;
        for (std::size_t i=1;i<alt.size();i+=2) snv&=alt[i]==',';
        if (!snv) continue;
        const auto base=nucleotide(reference.front());
        const auto allele=[&](char code) {
            if (code=='0') return base;
            if (code<'1' || code>'9' || 2u*(code-'1')>=alt.size()) return 'N';
            return nucleotide(alt[2*(code-'1')]);
        };
        const auto a=allele(genotype[0]),b=allele(genotype[2]);
        if (base=='N' || a=='N' || b=='N' || (base==a && base==b)) continue;
        it->second.sites.push_back({pos-1,{a,b}});
        ++total;
    }
    if (in.bad() || !total) throw std::runtime_error("no usable SNVs in "+path.string());
    for (auto& [name,chr] : index_) {
        if (chr.sites.empty()) continue;
        auto less=[](auto a,auto b){return a.position<b.position;};
        if (!std::is_sorted(chr.sites.begin(),chr.sites.end(),less))
            std::stable_sort(chr.sites.begin(),chr.sites.end(),less);
        chr.bins.resize((chr.length>>shift)+2);
        std::size_t j=0;
        for (std::size_t i=0;i<chr.bins.size();++i) {
            while (j<chr.sites.size() && (chr.sites[j].position>>shift)<i) ++j;
            chr.bins[i]=j;
        }
    }
}

void VariantIndex::overlaps(const SamRecord& r,std::vector<VariantHit>& hits) const {
    if (r.flag&4) return;
    const auto& chr=index_.at(r.rname);
    if (chr.sites.empty()) return;
    auto genome=r.position_1based-1;
    std::uint64_t read=0;
    for (auto [length,op] : r.cigar) {
        if (op=='I' || op=='S') { read+=length; continue; }
        if (op=='D' || op=='N') { genome+=length; continue; }
        if (op!='M' && op!='=' && op!='X') continue;
        if (!length || genome+length>chr.length || read+length>r.sequence.size())
            throw std::runtime_error("invalid variant alignment block");
        auto first=chr.sites.begin()+chr.bins[genome>>shift];
        auto last=chr.sites.begin()+chr.bins[((genome+length-1)>>shift)+1];
        auto it=std::lower_bound(first,last,genome,[](const Site& s,auto p){return s.position<p;});
        for (;it!=last && it->position<genome+length;++it) {
            auto offset=read+it->position-genome;
            const char base=nucleotide(r.sequence[offset]);
            auto alleles=it->bases;
            const unsigned allele=base=='N' ? 4 : base==alleles[0] ? 1 : base==alleles[1] ? 2 : 3;
            if (r.flag&16) {
                offset=r.sequence.size()-offset-1;
                for (auto& x : alleles) x=complement(x);
            }
            hits.push_back({it->position,std::uint32_t(offset),r.mate,allele,alleles});
        }
        read+=length;
        genome+=length;
    }
}

void VariantIndex::annotate(std::span<SamRecord> records,std::span<const VariantHit> hits) {
    std::string positions="i",alleles="c";
    for (const auto& hit : hits) {
        positions+=',';
        positions+=std::to_string(hit.position);
        alleles+=',';
        alleles+='0'+hit.allele;
    }
    for (auto& r : records) if (!(r.flag&4)) {
        r.tags.push_back({{'v','G'},'B',positions});
        r.tags.push_back({{'v','A'},'B',alleles});
    }
}

} // namespace krinon::star2711b
