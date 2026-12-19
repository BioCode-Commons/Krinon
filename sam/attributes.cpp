#include "attributes.hpp"

#include <algorithm>
#include <stdexcept>

namespace krinon::star2711b {
namespace {

struct Details {
    std::uint64_t nm=0;
    std::string md,motifs="c",introns="i",blocks="i",cigar;
    unsigned strands=0;
};

void tag(SamRecord& r,std::string_view name,char type,std::string value) {
    r.tags.push_back({{name[0],name[1]},type,std::move(value)});
}

SequenceWindow pin(ReferenceView ref,std::uint64_t start,std::uint64_t n) {
    auto result=ref.sequence->pin({GenomeOffset{start},GenomeOffset{start+n}});
    if (const auto* e=std::get_if<Failure>(&result)) throw std::runtime_error(e->message);
    return std::get<SequenceWindow>(std::move(result));
}
char letter(BaseCode x) {
    return x<BaseCode::N ? "ACGT"[static_cast<unsigned>(x)] : 'N';
}

} // namespace

unsigned intronCode(ReferenceView ref,std::uint64_t begin,std::uint64_t end,const SjdbEntry** entry) {
    const auto sj=ref.junctions.entries;
    const auto key=std::pair{begin,end};
    auto it=std::lower_bound(sj.begin(),sj.end(),key,[](const auto& x,const auto& pair){
        return std::pair{x.lookup_intron.begin.value,x.lookup_intron.end.value}<pair;
    });
    if (it!=sj.end() && it->lookup_intron.begin.value==begin && it->lookup_intron.end.value==end) {
        if (entry) *entry=&*it;
        return 20+unsigned(it->motif);
    }
    if (entry) *entry=nullptr;
    if (end-begin<4) return 0;
    const auto left=pin(ref,begin,2), right=pin(ref,end-2,2);
    const char bases[]={letter(left.bases[0]),letter(left.bases[1]),letter(right.bases[0]),letter(right.bases[1])};
    constexpr std::string_view motifs[]{"GTAG","CTAC","GCAG","CTGC","ATAC","GTAT"};
    for (unsigned i=0;i<6;++i) if (motifs[i]==std::string_view(bases,4)) return i+1;
    return 0;
}

namespace {

void describe(Details& d,const SamRecord& r,ReferenceView ref,std::uint64_t origin,
              std::uint64_t read_start,bool distance,bool junctions,bool blocks) {
    std::uint64_t pos=r.position_1based-1,q=0,matches=0;
    for (auto op : r.cigar) {
        const auto n=op.length;
        d.cigar+=std::to_string(n);
        d.cigar+=op.operation;
        switch (op.operation) {
        case 'M': case '=': case 'X':
            if (blocks) {
                d.blocks+=","+std::to_string(read_start+q+1)+","+std::to_string(read_start+q+n)+
                          ","+std::to_string(pos+1)+","+std::to_string(pos+n);
            }
            if (distance) {
                const auto view=pin(ref,origin+pos,n);
                for (std::uint64_t i=0;i<n;++i) {
                    const auto base=letter(view.bases[i]);
                    if (base!='N' && r.sequence[q+i]==base) ++matches;
                    else {
                        ++d.nm;
                        d.md+=std::to_string(matches);
                        d.md+=base;
                        matches=0;
                    }
                }
            }
            pos+=n;
            q+=n;
            break;
        case 'I': d.nm+=n; q+=n; break;
        case 'S': q+=n; break;
        case 'D':
            if (distance) {
                const auto view=pin(ref,origin+pos,n);
                d.nm+=n;
                d.md+=std::to_string(matches);
                d.md+='^';
                for (auto x : view.bases) d.md+=letter(x);
                matches=0;
            }
            pos+=n;
            break;
        case 'N':
            if (junctions) {
                const auto motif=intronCode(ref,origin+pos,origin+pos+n);
                d.motifs+=","+std::to_string(motif);
                d.introns+=","+std::to_string(pos+1)+","+std::to_string(pos+n);
                if (motif%20) d.strands|=motif%2 ? 1 : 2;
            }
            pos+=n;
            break;
        }
    }
    if (distance) d.md+=std::to_string(matches);
    if (junctions && d.motifs.size()==1) { d.motifs+=",-1"; d.introns+=",-1"; }
}

} // namespace

void SamAttributes::header(SamConfig& config) const {
    config.header_hd=hd;
    config.header_pg=pg;
    config.header_comments=comments;
    config.read_group_lines=groups;
}

AttributeWriter::AttributeWriter(const SamAttributes& settings,ReferenceView ref)
    : settings_(settings), ref_(ref) {
    for (const auto& c : ref.metadata->chromosomes) starts_.emplace(c.name,c.start.value);
    for (const auto& name : settings.tags) {
        distance_|=name=="NM" || name=="MD";
        junctions_|=name=="jI" || name=="jM" || name=="XS";
        blocks_|=name=="rB";
        mate_cigar_|=name=="MC";
    }
}

// Quantification and junction collection use the full alignment set.
// Only the emitted SAM/BAM records are renumbered after filtering.
void AttributeWriter::filterReferences(std::vector<SamRecord>& records) const {
    if (records.empty() || records.front().flag&4) return;
    const auto boundary=ref_.metadata->chromosomes.at(settings_.first_added).start.value;
    const auto original=[&](const SamRecord& r) { return !(r.flag&4) && starts_.at(r.rname)<boundary; };
    if (settings_.filter==SamAttributes::ReferenceFilter::Only) {
        if (std::any_of(records.begin(),records.end(),original)) records.clear();
        return;
    }
    std::erase_if(records,original);
    unsigned hits=0;
    std::uint64_t previous=UINT64_MAX;
    for (auto& r : records) if (!(r.flag&4)) {
        if (previous!=r.alignment_ordinal) {
            previous=r.alignment_ordinal;
            ++hits;
        }
        r.alignment_ordinal=hits-1;
        r.flag=(r.flag&~0x100u)|(hits==1 ? 0 : 0x100);
    }
    if (!hits) { records.clear(); return; }
    for (auto& r : records) if (!(r.flag&4)) {
        r.mapq=hits>=5 ? 0 : hits>=3 ? 1 : hits==2 ? 3 : 255;
        for (auto& f : r.tags) if (f.tag==std::array{'N','H'}) f.encoded_value=std::to_string(hits);
    }
}

void AttributeWriter::apply(FragmentId id,std::vector<SamRecord>& records) const {
    const auto& s=settings_;
    if (s.filter!=SamAttributes::ReferenceFilter::None) filterReferences(records);
    const auto rg=s.group_ids.empty() ? nullptr : &s.group_ids.at(s.group_ids.size()==1 ? 0 : id.file_group);
    if (s.max_hits!=UINT64_MAX) std::erase_if(records,[&](const auto& r) {
        return !(r.flag&4) && r.alignment_ordinal>=s.max_hits;
    });
    const auto number=s.number ? std::to_string(id.ordinal+1) : std::string{};
    for (std::size_t i=0;i<records.size();) {
        auto& first=records[i];
        if (first.flag&4) {
            if (s.bam) first.flag=(first.flag&s.flag_and)|s.flag_or;
            if (s.number) first.qname=number;
            // Unmapped BAM records have fixed tag order, independent of the mapped list.
            if (rg) {
                auto after=std::find_if(first.tags.begin(),first.tags.end(),[](const auto& field){
                    return field.tag[0]=='u' && field.tag[1]=='T';
                });
                if (after!=first.tags.end()) ++after;
                first.tags.insert(after,SamAuxField{{'R','G'},'Z',*rg});
            }
            for (const auto& k : s.tags) if (k=="cN") tag(first,k,'B',"i,0,0");
            ++i;
            continue;
        }
        const unsigned count=1+(i+1<records.size() && !(records[i+1].flag&4) &&
                                records[i+1].alignment_ordinal==first.alignment_ordinal);
        std::array<Details,2> details;
        if (distance_ || junctions_ || blocks_ || (count==2 && mate_cigar_))
        for (unsigned m=0;m<count;++m) {
            const auto& r=records[i+m];
            describe(details[m],r,ref_,starts_.at(r.rname),r.read_origin,
                     distance_,junctions_,blocks_);
        }
        const unsigned strand=details[0].strands|details[1].strands;
        for (unsigned m=0;m<count;++m) {
            auto& r=records[i+m];
            if (s.number) r.qname=number;
            r.flag=(r.flag&s.flag_and)|s.flag_or;
            if (r.mapq==255) r.mapq=s.unique_mapq;
            auto& d=details[m];
            auto source=std::move(r.tags);
            r.tags.clear();
            r.tags.reserve(s.tags.size());
            for (const auto& k : s.tags) {
                if (k=="HI") tag(r,k,'i',std::to_string(r.alignment_ordinal+s.hi_start));
                else if (k=="NM") tag(r,k,'i',std::to_string(d.nm));
                else if (k=="MD") tag(r,k,'Z',d.md);
                else if (k=="MC") { if (count==2) tag(r,k,'Z',details[1-m].cigar); }
                else if (k=="jI") tag(r,k,'B',d.introns);
                else if (k=="jM") tag(r,k,'B',d.motifs);
                else if (k=="XS") { if (strand==1 || strand==2) tag(r,k,'A',strand==1 ? "+" : "-"); }
                else if (k=="RG" && rg) tag(r,k,'Z',*rg);
                else if (k=="rB") tag(r,k,'B',d.blocks);
                else if (k=="cN") tag(r,k,'B',"i,0,0");
                else for (const auto& f : source)
                    if (f.tag[0]==k[0] && f.tag[1]==k[1]) { r.tags.push_back(f); break; }
            }
        }
        i+=count;
    }
}

} // namespace krinon::star2711b
