#include "transform.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace krinon::star2711b {
namespace {
using Bases=std::vector<BaseCode>;

struct Builder {
    std::shared_ptr<GenomeStorage> storage=std::make_shared<GenomeStorage>();
    std::shared_ptr<Bases> bases=std::make_shared<Bases>();
    explicit Builder(const GenomeStorage& source) {
        storage->chromosome_bin_bits=source.chromosome_bin_bits;
        storage->metadata.coordinate_schema=source.metadata.coordinate_schema;
    }
    void finish(std::string name,std::uint64_t start) {
        if (bases->size()==start) throw std::invalid_argument("empty transformed reference: "+name);
        auto& refs=storage->metadata.chromosomes;
        refs.push_back({ChromosomeId{refs.size()},std::move(name),GenomeOffset{start},bases->size()-start});
        const auto bin=std::uint64_t{1}<<storage->chromosome_bin_bits;
        bases->resize(((bases->size()+1)/bin+1)*bin,BaseCode::GenomePadding);
    }
    std::shared_ptr<const GenomeStorage> release() {
        storage->forward=*bases;
        storage->sequence_storage=bases;
        storage->metadata.real_genome_end.value=bases->size();
        return storage;
    }
};

std::shared_ptr<const GenomeStorage> transcripts(const GenomeStorage& source,AnnotationCatalog& model,
                                                 const std::filesystem::path& dir) {
    if (model.exons.empty()) throw std::invalid_argument("Transcriptome requires annotated exons");
    Builder out(source);
    std::ofstream fasta(dir/"transcriptSequences.fasta");
    auto& seq=*out.bases;
    for (auto& t:model.transcripts) {
        const auto start=seq.size();
        std::sort(t.exon_indices.begin(),t.exon_indices.end(),[&](auto a,auto b) {
            return model.exons[a].interval.begin.value<model.exons[b].interval.begin.value;
        });
        for (auto i:t.exon_indices) {
            const auto& span=model.exons[i].interval;
            seq.insert(seq.end(),source.forward.begin()+span.begin.value,source.forward.begin()+span.end.value);
        }
        if (t.strand==Strand::Minus) {
            std::reverse(seq.begin()+start,seq.end());
            for (auto i=start;i<seq.size();++i)
                if (seq[i]<BaseCode::N) seq[i]=BaseCode(3-unsigned(seq[i]));
        }
        std::string line;
        line.reserve(seq.size()-start);
        for (auto i=start;i<seq.size();++i) line.push_back("ACGTN"[unsigned(seq[i])]);
        fasta << '>' << t.external_id << '\n' << line << '\n';
        out.finish(t.external_id,start);
    }
    fasta.close();
    if (!fasta) throw std::runtime_error("cannot write transcript sequences");
    return out.release();
}

struct Variant {
    std::uint64_t position;
    std::string ref,alt;
};
using Changes=std::vector<std::vector<Variant>>;

BaseCode base(char letter) {
    switch (letter) {
        case 'A': case 'a': return BaseCode::A;
        case 'C': case 'c': return BaseCode::C;
        case 'G': case 'g': return BaseCode::G;
        case 'T': case 't': return BaseCode::T;
        case 'N': case 'n': return BaseCode::N;
        default: throw std::invalid_argument("genome transformation requires literal VCF alleles");
    }
}

unsigned allele(std::string_view token) {
    unsigned n=0;
    auto [end,ec]=std::from_chars(token.data(),token.data()+token.size(),n);
    if (ec!=std::errc{} || end!=token.data()+token.size())
        throw std::invalid_argument("invalid phased genotype in --genomeTransformVCF");
    return n;
}

Changes readChanges(const GenomeStorage& source,const ReferenceTransform& opts) {
    const auto& refs=source.metadata.chromosomes;
    std::unordered_map<std::string,std::uint64_t> names;
    for (const auto& chr:refs) names.emplace(chr.name,chr.id.value);
    Changes changes(refs.size()*opts.copies);
    std::ifstream input(opts.vcf);
    if (!input) throw std::invalid_argument("cannot open --genomeTransformVCF");
    std::string line;
    while (std::getline(input,line)) {
        if (line.empty() || line.front()=='#') continue;
        std::istringstream fields(line);
        std::string chr,id,ref,alt,ignore,format,sample;
        std::uint64_t pos=0;
        if (!(fields>>chr>>pos>>id>>ref>>alt) || !pos) throw std::invalid_argument("invalid VCF record");
        auto found=names.find(chr);
        if (found==names.end() || alt=="." || alt=="*") continue;
        const auto& c=refs[found->second];
        if (--pos>=c.length || ref.size()>c.length-pos)
            throw std::invalid_argument("VCF position outside "+chr);
        pos+=c.start.value;
        for (std::uint64_t i=0;i<ref.size();++i)
            if (base(ref[i])!=source.forward[pos+i])
                throw std::invalid_argument("VCF reference mismatch on "+chr);
        std::array<unsigned,2> gt{1,0};
        if (opts.copies==2) {
            if (!(fields>>ignore>>ignore>>ignore>>format>>sample) || format.substr(0,format.find(':'))!="GT")
                throw std::invalid_argument("Diploid requires a phased first sample with GT first");
            const std::string_view code=std::string_view(sample).substr(0,sample.find(':'));
            const auto split=code.find('|');
            if (split==code.npos) throw std::invalid_argument("Diploid requires phased genotypes");
            gt={allele(code.substr(0,split)),allele(code.substr(split+1))};
        }
        for (unsigned h=0;h<opts.copies;++h) {
            if (!gt[h]) continue;
            std::string_view choices=alt;
            for (unsigned i=1;i<gt[h];++i) {
                const auto comma=choices.find(',');
                if (comma==choices.npos) throw std::invalid_argument("VCF genotype allele out of range");
                choices.remove_prefix(comma+1);
            }
            auto selected=choices.substr(0,choices.find(','));
            if (selected.empty()) throw std::invalid_argument("empty VCF allele");
            changes[h*refs.size()+found->second].push_back({pos,ref,std::string(selected)});
        }
    }
    if (!input.eof()) throw std::runtime_error("cannot read VCF");
    return changes;
}

struct Block { std::uint64_t original,length,output; };

// Match intervals are half-open. A deleted boundary is clipped inward.
std::uint64_t project(std::span<const Block> blocks,std::uint64_t point,bool first) {
    auto it=std::upper_bound(blocks.begin(),blocks.end(),point,
        [](std::uint64_t p,const Block& b){return p<b.original;});
    const auto& b=*std::prev(it);
    if (point<b.original+b.length) return b.output+point-b.original;
    return first && it!=blocks.end() ? it->output : b.output+b.length-1;
}

void appendModel(const AnnotationCatalog& model,AnnotationCatalog& out,std::span<const Block> blocks,
                 std::uint64_t offset,const std::string& suffix) {
    const auto genes=out.genes.size(),transcripts=out.transcripts.size();
    for (const auto& g:model.genes)
        out.genes.push_back({GeneId{genes+g.id.value},g.external_id+suffix,g.name,g.biotype});
    for (const auto& t:model.transcripts)
        out.transcripts.push_back({TranscriptId{transcripts+t.id.value},t.external_id+suffix,t.strand,{}});
    for (auto exon:model.exons) {
        auto& span=exon.interval;
        span.begin.value=project(blocks,span.begin.value,true);
        span.end.value=project(blocks,span.end.value-1,false)+1;
        if (span.begin.value>=span.end.value) continue;
        exon.chromosome.value+=offset;
        exon.gene.value+=genes;
        exon.transcript.value+=transcripts;
        exon.encounter_order=out.exons.size();
        out.transcripts[exon.transcript.value].exon_indices.push_back(out.exons.size());
        out.exons.push_back(exon);
    }
}

} // namespace

std::shared_ptr<const GenomeStorage> transformReference(const GenomeStorage& source,
        AnnotationCatalog& model,const ReferenceTransform& opts,const std::filesystem::path& dir) {
    if (opts.transcriptome) return transcripts(source,model,dir);
    auto changes=readChanges(source,opts);
    Builder out(source);
    auto& seq=*out.bases;
    seq.reserve(source.forward.size()*opts.copies);
    std::vector<Block> blocks;
    AnnotationCatalog updated{};
    updated.diagnostics=std::move(model.diagnostics);
    updated.active=model.active;
    for (unsigned h=0;h<opts.copies;++h) {
        const auto suffix=opts.copies==1 ? "" : h==0 ? "_h1" : "_h2";
        const auto first=blocks.size(),offset=out.storage->metadata.chromosomes.size();
        for (const auto& c:source.metadata.chromosomes) {
            auto& list=changes[offset+c.id.value];
            std::stable_sort(list.begin(),list.end(),[](const Variant& a,const Variant& b){
                return a.position<b.position;
            });
            const auto start=seq.size();
            std::uint64_t old=c.start.value,covered=old;
            blocks.push_back({old,0,start});
            for (const auto& v:list) {
                const auto end=v.position+v.ref.size();
                const bool overlaps=v.position<covered;
                covered=std::max(covered,end);
                if (overlaps) continue;
                seq.insert(seq.end(),source.forward.begin()+old,source.forward.begin()+v.position);
                for (const char ch:v.alt) seq.push_back(base(ch));
                old=end;
                if (v.ref.size()!=v.alt.size()) {
                    blocks.back().length=v.position+std::min(v.ref.size(),v.alt.size())-blocks.back().original;
                    blocks.push_back({old,0,seq.size()});
                }
            }
            const auto end=c.start.value+c.length;
            seq.insert(seq.end(),source.forward.begin()+old,source.forward.begin()+end);
            blocks.back().length=end-blocks.back().original;
            out.finish(c.name+suffix,start);
        }
        appendModel(model,updated,std::span(blocks).subspan(first),offset,suffix);
    }
    std::ofstream table(dir/"transformGenomeBlocks.tsv");
    table << blocks.size() << "\t-1\n";
    for (const auto& b:blocks) table << b.output << '\t' << b.length << '\t' << b.original << '\n';
    table.close();
    if (!table) throw std::runtime_error("cannot write coordinate conversion table");
    model=std::move(updated);
    return out.release();
}

} // namespace krinon::star2711b
