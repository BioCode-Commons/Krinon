#include "transcript_writer.hpp"
#include "../output/bgzf.hpp"

#include <algorithm>
#include <charconv>
#include <stdexcept>

namespace krinon::star2711b {
namespace {

ReferenceMetadata makeTargets(const TranscriptIndex& index) {
    ReferenceMetadata meta{};
    meta.chromosomes.reserve(index.entries().size());
    for (const auto& tr : index.entries())
        meta.chromosomes.push_back({ChromosomeId{meta.chromosomes.size()},tr.name,GenomeOffset{0},tr.length});
    return meta;
}

char complement(char c) {
    switch (c) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    case 'T': return 'A';
    default: return 'N';
    }
}

void project(SamRecord& record,const TranscriptMatch& match,unsigned m) {
    const auto& tr=*match.transcript;
    record.rname=tr.name;
    record.position_1based=1+(tr.strand==2 ? tr.length-match.end[m] : match.begin[m]);
    auto& cigar=record.cigar;
    std::size_t n=0;
    for (auto op : cigar) {
        if (op.operation=='N') continue;
        if (n && cigar[n-1].operation==op.operation) cigar[n-1].length+=op.length;
        else cigar[n++]=op;
    }
    cigar.resize(n);
    if (tr.strand==2) {
        record.flag^=(record.flag&1) ? 0x30 : 0x10;
        std::reverse(cigar.begin(),cigar.end());
        auto& seq=record.sequence;
        std::reverse(seq.begin(),seq.end());
        std::transform(seq.begin(),seq.end(),seq.begin(),complement);
        std::reverse(record.quality.begin(),record.quality.end());
    }
}

std::uint64_t mismatches(const SamRecord& record) {
    for (const auto& tag : record.tags) if (tag.tag[0]=='n' && tag.tag[1]=='M') {
        unsigned n=0;
        const auto& s=tag.encoded_value;
        std::from_chars(s.data(),s.data()+s.size(),n);
        return n;
    }
    return 0;
}

} // namespace

TranscriptWriter::TranscriptWriter(const std::filesystem::path& dir,ReferenceView ref,std::size_t genes,
                                   const TranscriptOptions& options,const std::string& prefix,unsigned threads)
    : index_(dir,*ref.metadata,genes),options_(options),sequence_(ref.sequence),
      targets_(makeTargets(index_)),codec_(targets_) {
    for (unsigned i=0;i<threads;++i) rng_.emplace_back(options.random_seed*(i+1));
    for (const auto& c : ref.metadata->chromosomes) chromosomes_.emplace(c.name,&c);
    file_.open(prefix+"Aligned.toTranscriptome.out.bam",options.stdout_bam);
    std::string text;
    for (const auto& c : targets_.chromosomes)
        text+="@SQ\tSN:"+c.name+"\tLN:"+std::to_string(c.length)+"\n";
    submit(codec_.header(text,false));
}

bool TranscriptWriter::extend(SamRecord& r,std::uint64_t& errors) const {
    const auto& chr=*chromosomes_.at(r.rname);
    const auto left=r.cigar.front().operation=='S' ? r.cigar.front().length : 0;
    const auto right=r.cigar.back().operation=='S' ? r.cigar.back().length : 0;
    if (!left && !right) return true;
    if (r.position_1based<=left) return false;
    auto start=r.position_1based-1,end=start;
    for (const auto& op : r.cigar)
        if (op.operation!='S' && op.operation!='I' && op.operation!='H') end+=op.length;
    if (end+right>chr.length) return false;
    const auto check=[&](std::uint64_t pos,std::string_view bases) {
        const auto offset=chr.start.value+pos;
        auto window=sequence_->pin({GenomeOffset{offset},GenomeOffset{offset+bases.size()}});
        if (auto* e=std::get_if<Failure>(&window)) throw std::runtime_error(e->message);
        const auto codes=std::get<SequenceWindow>(window).bases;
        for (std::size_t j=0;j<bases.size();++j) {
            auto base=static_cast<unsigned>(codes[j]);
            if (base<4 && bases[j]!='N' && bases[j]!="ACGT"[base]) ++errors;
        }
    };
    const std::string_view sequence=r.sequence;
    if (left) {
        check(start-left,sequence.substr(0,left));
        r.position_1based-=left;
        r.cigar.front().operation='M';
    }
    if (right) {
        check(end,sequence.substr(sequence.size()-right));
        r.cigar.back().operation='M';
    }
    return true;
}

void TranscriptWriter::append(std::string& out,std::span<const SamRecord> records,unsigned worker) {
    if (records.empty()) return;
    if (std::none_of(records.begin(),records.end(),[](const auto& r){return !(r.flag&4);})) {
        for (const auto& r : records) codec_.append(out,r,false);
        return;
    }
    const unsigned mates=(records.front().flag&1) ? 2 : 1;
    std::vector<TranscriptMatch> matches;
    std::vector<SamRecord> projected;
    while (!records.empty()) {
        std::size_t size=1;
        while (size<records.size() && records[size].alignment_ordinal==records[0].alignment_ordinal) ++size;
        auto group=records.first(size);
        records=records.subspan(size);
        if (size!=mates) continue;
        bool eligible=true,clipped=false;
        std::uint64_t length=0;
        for (const auto& r : group) {
            if ((r.flag&4) || r.cigar.empty()) { eligible=false; break; }
            length+=r.sequence.size();
            for (auto op : r.cigar) {
                if (!options_.allow_indels && (op.operation=='I' || op.operation=='D')) eligible=false;
                if (op.operation=='S') clipped=true;
            }
        }
        if (!eligible) continue;
        std::array<SamRecord,2> extended;
        if (!options_.allow_clips && clipped) {
            auto errors=mismatches(group.front());
            for (unsigned i=0;i<mates;++i) {
                extended[i]=group[i];
                if (!extend(extended[i],errors)) eligible=false;
            }
            const auto limit=std::min<std::uint64_t>(10,0.3*(length-(mates==1)));
            if (!eligible || errors>limit) continue;
            group=std::span(extended).first(mates);
        }
        matches.clear();
        index_.scan(group,&matches);
        for (const auto& match : matches) {
            const auto offset=projected.size();
            for (unsigned i=0;i<mates;++i) {
                auto& r=projected.emplace_back(group[i]);
                project(r,match,i);
            }
            if (mates==2) {
                auto& a=projected[offset];
                auto& b=projected[offset+1];
                if (match.transcript->strand==2) std::swap(a,b);
                // STAR's alignBAM marks every two-mate transcript match
                // as properly paired, even if the genomic ends protruded.
                a.flag|=2;
                b.flag|=2;
                a.mate_position_1based=b.position_1based;
                b.mate_position_1based=a.position_1based;
                a.template_length=std::int64_t(match.end[1])-match.begin[0];
                if (options_.outer_template) {
                    a.template_length=std::max(match.end[0],match.end[1])-std::min(match.begin[0],match.begin[1]);
                    if (a.position_1based>b.position_1based) a.template_length=-a.template_length;
                }
                b.template_length=-a.template_length;
            }
        }
    }
    const auto nh=projected.size()/mates;
    // STAR consumes one draw per genomically mapped fragment, including those with zero transcript
    // matches. Each worker has its own engine.
    const auto primary=std::size_t(std::uniform_real_distribution<double>{}(rng_[worker])*nh);
    for (std::size_t i=0;i<projected.size();++i) {
        auto& r=projected[i];
        r.flag=(r.flag&~0x100u)|(i/mates==primary ? 0 : 0x100u);
        r.mapq=nh>=5 ? 0 : nh>=3 ? 1 : nh==2 ? 3 : 255;
        r.tags.clear();
        r.tags.push_back({{'N','H'},'i',std::to_string(nh)});
        r.tags.push_back({{'H','I'},'i',std::to_string(i/mates+1)});
        codec_.append(out,r,false);
    }
}

void TranscriptWriter::submit(std::string_view data) {
    if (data.empty()) return;
    BgzfEncoder encoder(options_.compression);
    std::string buffer;
    encoder.compress(data,buffer);
    std::lock_guard lock(mutex_);
    file_.write(buffer.data(),buffer.size());
}

void TranscriptWriter::finish() {
    file_<<BgzfEncoder::eof();
    file_.close();
}

} // namespace krinon::star2711b
