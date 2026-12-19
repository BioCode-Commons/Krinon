#include "original_coordinates.hpp"
#include "attributes.hpp"

#include <algorithm>
#include <istream>
#include <stdexcept>

namespace krinon::star2711b {

OriginalCoordinates::OriginalCoordinates(std::istream& table,
    const ReferenceMetadata& source, ReferenceView target, std::uint64_t minimum)
    : target_(target), minimum_(minimum),
      diploid_(source.chromosomes.size()==2*target.metadata->chromosomes.size()) {
    std::uint64_t count;
    int orientation;
    if (!(table>>count>>orientation) || orientation!=-1 || !count ||
        target.metadata->chromosomes.empty() ||
        (!diploid_ && source.chromosomes.size()!=target.metadata->chromosomes.size()))
        throw std::runtime_error("invalid genome transformation table");
    std::uint64_t previous=0;
    for (std::uint64_t i=0;i<count;++i) {
        Block b;
        if (!(table>>b.start>>b.length>>b.original) || b.start<previous ||
            b.start>source.real_genome_end.value || b.length>source.real_genome_end.value-b.start ||
            b.original>target.metadata->real_genome_end.value ||
            b.length>target.metadata->real_genome_end.value-b.original)
            throw std::runtime_error("invalid transformation interval "+std::to_string(i));
        previous=b.start+b.length;
        if (b.length) blocks_.push_back(b);
    }
    if (blocks_.empty()) throw std::runtime_error("empty genome transformation");
}

bool OriginalCoordinates::translate(const AlignmentCandidate& src, AlignmentCandidate& dst) const {
    const auto& refs=target_.metadata->chromosomes;
    const auto& chr=refs[src.chromosome.value%refs.size()];
    dst.chromosome=chr.id;
    dst.chromosome_start=chr.start.value;
    dst.orientation=src.orientation;
    dst.original_read_orientation=src.original_read_orientation;
    dst.window=src.window;
    dst.single_mate=src.single_mate;
    dst.metrics=src.metrics; // AS and nM describe alignment to the sampled haplotype.
    dst.read_length=src.read_length;
    dst.original_read_start=src.original_read_start;
    dst.blocks.reserve(src.blocks.size());
    dst.boundaries.reserve(src.boundaries.size());

    auto append=[&](AlignmentBlock next) {
        if (next.genome_start.value<chr.start.value ||
            next.genome_start.value+next.length>chr.start.value+chr.length) return false;
        if (!dst.blocks.empty()) {
            auto& last=dst.blocks.back();
            AlignmentBoundary edge{};
            edge.kind=BoundaryKind::MateGap;
            if (last.mate==next.mate) {
                const auto left=last.genome_start.value+last.length;
                const auto read=last.read_start.value+last.length;
                if (next.genome_start.value<left || next.read_start.value<read) return false;
                const auto dg=next.genome_start.value-left, dr=next.read_start.value-read;
                // Collapse substitutions. Any residual gap lives on only one axis.
                if (dg==dr) {
                    last.length+=dr+next.length;
                    return true;
                }
                const auto common=std::min(dg,dr);
                next.genome_start.value-=common;
                next.read_start.value-=common;
                next.length+=common;
                if (dr>dg) edge.kind=BoundaryKind::Insertion;
                else {
                    const SjdbEntry* annotation=nullptr;
                    const auto code=intronCode(target_,left,next.genome_start.value,&annotation);
                    if (!annotation && dg-dr<minimum_) edge.kind=BoundaryKind::Deletion;
                    else {
                        edge.kind=BoundaryKind::Intron;
                        edge.annotation=annotation!=nullptr;
                        edge.motif=Motif(code%20);
                        if (annotation) {
                            edge.strand=annotation->strand;
                            edge.shift_left=annotation->shift_left;
                            edge.shift_right=annotation->shift_right;
                            if (edge.motif==Motif::Noncanonical && edge.shift_left) {
                                if (last.length<=edge.shift_left) return false;
                                last.length-=edge.shift_left;
                                next.genome_start.value-=edge.shift_left;
                            }
                        }
                    }
                }
            }
            dst.boundaries.push_back(edge);
        }
        dst.blocks.push_back(next);
        return true;
    };

    for (const auto& exon:src.blocks) {
        const auto start=exon.genome_start.value, end=start+exon.length;
        auto it=std::lower_bound(blocks_.begin(),blocks_.end(),start,
            [](const Block& b,auto x){return b.start+b.length<=x;});
        for (;it!=blocks_.end() && it->start<end;++it) {
            const auto left=std::max(start,it->start), right=std::min(end,it->start+it->length);
            if (!append({ReadOffset{exon.read_start.value+(left-start)},
                         GenomeOffset{it->original+(left-it->start)},right-left,exon.mate,{}}))
                return false;
        }
    }
    if (dst.blocks.empty()) return false;
    const auto& first=dst.blocks.front();
    const auto& last=dst.blocks.back();
    dst.read_start=first.read_start;
    dst.genome_start=first.genome_start;
    dst.genome_length=std::max(first.genome_start.value+first.length,
        last.genome_start.value+last.length)-first.genome_start.value;
    if (first.mate==last.mate) dst.single_mate=first.mate;
    return true;
}

void OriginalCoordinates::project(const CandidateSet& source, const SelectionResult& hits,
    const SelectionConfig& config, CandidateSet& out, SelectionResult& selected,
    FilterDecision& decision) const {
    out.generation=target_.generation;
    auto& list=out.candidates;
    list.reserve(hits.ordered.size());
    selected.ordered.reserve(hits.ordered.size());
    std::size_t translated=0, best_slot=hits.ordered.size();
    std::optional<CandidateId> previous_best;
    for (const auto& hit:hits.ordered) {
        AlignmentCandidate c{};
        if (!translate(source.candidates[hit.candidate.value],c)) continue;
        if (hits.best && hits.best->value==hit.candidate.value) {
            best_slot=translated;
            previous_best=CandidateId{list.size()};
        }
        ++translated;
        if (diploid_) {
            // STAR 2.7.11b collapses placements sharing the unclipped
            // first position even when mate two has different placements.
            // Keep the later copy on a tie. Only compare the selected hits,
            // never the much larger set of intermediate window candidates.
            const auto offset=[](const AlignmentBlock& b){return b.genome_start.value-b.read_start.value;};
            auto same=std::find_if(selected.ordered.begin(),selected.ordered.end(),[&](auto other){
                const auto& a=list[other.candidate.value];
                return a.chromosome.value==c.chromosome.value && a.orientation==c.orientation &&
                       offset(a.blocks.front())==offset(c.blocks.front());
            });
            if (same!=selected.ordered.end()) {
                if (list[same->candidate.value].metrics.score>c.metrics.score) continue;
                selected.ordered.erase(same);
            }
        }
        c.id=CandidateId{list.size()};
        selected.ordered.push_back({c.id,hit.primary,hit.original_read_start,c.genome_start.value-c.chromosome_start});
        list.push_back(std::move(c));
    }
    selected.candidate_count=selected.ordered.size();
    selected.normalized_coordinates_valid=true;
    if (selected.ordered.empty()) {
        decision={MappingClass::Unmapped,UnmappedReason::NoGoodWindow,0};
        return;
    }
    for (const auto& hit:selected.ordered) {
        const auto score=list[hit.candidate.value].metrics.score;
        if (!out.best || score>selected.best_score) {
            selected.best_score=score;
            selected.best=out.best=hit.candidate;
        }
    }
    // The conversion pass in STAR marks the first surviving alignment
    // without clearing primary flags copied from the haplotype alignments.
    if (config.outSAMprimaryFlag=="AllBestScore") {
        for (auto& hit:selected.ordered)
            hit.primary=list[hit.candidate.value].metrics.score==selected.best_score;
    } else selected.ordered.front().primary=true;
    // STAR obtains the unmapped-mate fields from the previous best slot
    // after compacting haplotype duplicates in place. Keep the actual
    // maximum in the selection and use the same slot for SAM projection.
    if (diploid_ && previous_best)
        out.best=best_slot<selected.ordered.size() ?
            selected.ordered[best_slot].candidate : *previous_best;
    const bool unique=selected.candidate_count==1;
    decision={unique ? MappingClass::Unique : MappingClass::Multiple,UnmappedReason::None,unique ? -1 : -2};
}

} // namespace krinon::star2711b
