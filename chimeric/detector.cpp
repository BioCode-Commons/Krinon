#include "detector.hpp"

#include <algorithm>
#include <sstream>

namespace krinon::star2711b::chimeric {
namespace {

std::string cigar(const Arm& arm,const MappingRead& read) {
    const auto left=read.mates[read.mates.size()>1 && arm.reverse()].original_length;
    const auto& first=arm.block(0);
    const auto& last=arm.block(arm.size()-1);
    std::string text;
    const auto put=[&](std::int64_t n,char op) { text+=std::to_string(n); text+=op; };
    const auto clip=[&](std::int64_t n) { if (n>0) put(n,'S'); };
    const auto start=first.read_start.value;
    clip(start<left ? start : start-left-1);
    put(first.length,'M');
    for (std::size_t i=1;i<arm.size();++i) {
        const auto& x=arm.block(i-1);
        const auto& y=arm.block(i);
        const auto& boundary=arm.source->boundaries[i-1];
        const auto gap=std::int64_t(y.genome_start.value)-std::int64_t(x.genome_start.value+x.length);
        if (gap<0) put(gap,'p');
        else if (boundary.kind==BoundaryKind::MateGap) {
            clip(left-x.read_start.value-x.length);
            put(gap,'p');
            clip(y.read_start.value-left-1);
        } else {
            const auto insert=y.read_start.value-x.read_start.value-x.length;
            if (insert) put(insert,'I');
            if (boundary.kind==BoundaryKind::Intron || boundary.annotation==1) put(gap,'N');
            else if (gap) put(gap,'D');
        }
        put(y.length,'M');
    }
    const auto stop=last.read_start.value<left ? left : read.budget.legacy_original_pair_length+1;
    clip(stop-last.read_start.value-last.length);
    return text;
}

} // namespace

Detector::Detector(Config config,const ScoreConfig& score,std::span<const BaseCode> genome,
                   const ReferenceMetadata& ref,const std::string& prefix,std::vector<std::string> groups)
    : config_(config),score_(score),genome_(genome),ref_(ref),groups_(std::move(groups)) {
    if (!config.junctions) return;
    junctions_.exceptions(std::ios::badbit|std::ios::failbit);
    junctions_.open(prefix+"Chimeric.out.junction");
    if (config.multiple)
        junctions_ << "chr_donorA\tbrkpt_donorA\tstrand_donorA\tchr_acceptorB\tbrkpt_acceptorB\tstrand_acceptorB"
                      "\tjunction_type\trepeat_left_lenA\trepeat_right_lenB\tread_name\tstart_alnA\tcigar_alnA"
                      "\tstart_alnB\tcigar_alnB\tnum_chim_aln\tmax_poss_aln_score\tnon_chim_aln_score"
                      "\tthis_chim_aln_score\tbestall_chim_aln_score\tPEmerged_bool\treadgrp\n";
}

void Detector::openRecords(ReferenceView view,const SamAttributes& attributes,SamConfig sam,
                           const std::string& prefix,std::span<const std::byte> header) {
    if (config_.within || config_.separate)
        records_.emplace(config_,view,attributes,std::move(sam),prefix).header(header);
}

bool Detector::detect(const MappingRead& read,std::string_view name,const CandidateSet& candidates,
                      const SelectionResult& selection,const FilterDecision& decision,FragmentId id,ProjectedOutput& output,
                      const RecordInput& input,unsigned paired_length) {
    const bool merged=paired_length!=0;
    if (config_.summary) {
        reads_.fetch_add(1,std::memory_order_relaxed);
        if (decision.mapping==MappingClass::Unique) unique_.fetch_add(1,std::memory_order_relaxed);
        if (decision.mapping==MappingClass::Multiple) multi_.fetch_add(1,std::memory_order_relaxed);
    }
    if (!candidates.best || candidates.candidates.size()<2) return false;
    const auto& best=candidates.candidates[candidates.best->value];
    if (best.blocks.empty()) return false;
    const Search search{config_,score_,genome_,read,candidates,selection,read.mates[0].clipped_length,
                        read.budget.legacy_Lread,best.metrics.score,int(read.budget.biological_bases)};
    Junction single;
    std::vector<Junction> multiple;
    std::span<const Junction> hits;
    if (config_.multiple) {
        // Merged reads pass this gate on the projected paired score,
        // then compare segments in single-read coordinates.
        const auto drop=merged ? int(paired_length)-selection.best_score : search.possible-search.normal;
        if (drop<int(config_.nonchim_drop)) return false;
        multiple=search.multiple();
        if (multiple.empty()) return false;
        hits=multiple;
    } else {
        if (!search.unique(single)) return false;
        hits={&single,1};
    }
    const auto top=std::max_element(hits.begin(),hits.end(),[](auto& a,auto& b){return a.score<b.score;});
    if (records_) records_->write(search,input,hits,*top,output,merged);
    if (config_.within && config_.summary) {
        if (decision.mapping==MappingClass::Unique) unique_.fetch_sub(1,std::memory_order_relaxed);
        if (decision.mapping==MappingClass::Multiple) multi_.fetch_sub(1,std::memory_order_relaxed);
    }
    if (!config_.junctions) return true;
    std::ostringstream lines;
    for (const auto& hit : hits) {
        const auto& a=ref_.chromosomes.at(hit.left.source->chromosome.value);
        const auto& b=ref_.chromosomes.at(hit.right.source->chromosome.value);
        lines << a.name << '\t' << hit.donor-a.start.value+1 << '\t' << (hit.left.reverse() ? '-' : '+')
              << '\t' << b.name << '\t' << hit.acceptor-b.start.value+1 << '\t' << (hit.right.reverse() ? '-' : '+')
              << '\t' << hit.motif << '\t' << hit.left_repeat << '\t' << hit.right_repeat << '\t' << name
              << '\t' << hit.left.block(0).genome_start.value-a.start.value+1 << '\t' << cigar(hit.left,read)
              << '\t' << hit.right.block(0).genome_start.value-b.start.value+1 << '\t' << cigar(hit.right,read);
        if (config_.multiple)
            lines << '\t' << hits.size() << '\t' << search.possible << '\t' << search.normal
                  << '\t' << hit.score << '\t' << top->score << '\t' << merged;
        if (!groups_.empty()) lines << '\t' << groups_.at(groups_.size()==1 ? 0 : id.file_group);
        lines << '\n';
    }
    if (config_.multiple && config_.solo) {
        output.barcode_writer=std::make_shared<BarcodeWriter>(
            [this,data=std::move(lines).str()](std::string_view cb,std::string_view umi) {
                std::string_view rest(data);
                std::lock_guard lock(mutex_);
                while (!rest.empty()) {
                    const auto end=rest.find('\n');
                    junctions_ << rest.substr(0,end) << '\t' << cb << '\t' << umi << '\n';
                    rest.remove_prefix(end+1);
                }
            });
    } else {
        std::lock_guard lock(mutex_);
        junctions_ << lines.view();
    }
    return true;
}

void Detector::finish(const std::string& command) {
    if (records_) records_->finish();
    if (!config_.junctions) return;
    if (config_.summary)
        junctions_ << "# 2.7.11b   " << command << "\n# Nreads " << reads_.load()
                   << "\tNreadsUnique " << unique_.load() << "\tNreadsMulti " << multi_.load() << '\n';
    junctions_.close();
}

} // namespace krinon::star2711b::chimeric
