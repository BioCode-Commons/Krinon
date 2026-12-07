#include "candidate_reuse.hpp"
#include <cstring>
#include <type_traits>
namespace krinon::star2711b::reuse_detail {
namespace {
struct Writer {
    std::span<std::byte> bytes; std::size_t n=0; bool ok=true;
    template<class T> void integer(T v) {
        using U=std::make_unsigned_t<T>; auto u=static_cast<U>(v);
        if(sizeof(T)>bytes.size()-n){ok=false;return;}
        for(unsigned i=0;i<sizeof(T);++i)bytes[n++]=std::byte((u>>(8*i))&255);
    }
    void u64(std::uint64_t v){integer(v);} void u8(std::uint8_t v){integer(v);}
    template<class T> void id(T v){u64(v.value);}
    template<class T> void enumeration(T v){u8(static_cast<std::uint8_t>(v));}
    template<class T> void optionalId(const std::optional<T>& v){u8(v.has_value());if(v)id(*v);}
};
struct Reader {
    std::span<const std::byte> bytes; std::size_t n=0; bool ok=true;
    template<class T> T integer(){
        using U=std::make_unsigned_t<T>;U v=0;
        if(sizeof(T)>bytes.size()-n){ok=false;return 0;}
        for(unsigned i=0;i<sizeof(T);++i)v|=U(std::to_integer<unsigned>(bytes[n++]))<<(8*i);
        return static_cast<T>(v);
    }
    std::uint64_t u64(){return integer<std::uint64_t>();} std::uint8_t u8(){return integer<std::uint8_t>();}
    template<class T> void id(T& v){v.value=u64();}
    template<class T> void enumeration(T& v){v=static_cast<T>(u8());}
    template<class T> void optionalId(std::optional<T>& v){if(u8()){T x{};id(x);v=x;}else v.reset();}
    template<class T> void count(std::vector<T>& v){const auto count=u64();if(count>bytes.size()){ok=false;return;}v.resize(count);}
};
void metrics(Writer& w,const AlignmentMetrics& m){
 w.integer(m.score);w.u64(m.matches);w.u64(m.mismatches);w.u64(m.mapped_length);w.u64(m.extension_length);
 w.u64(m.gap_count);w.u64(m.gap_bases);w.u64(m.deletion_count);w.u64(m.deletion_bases);
 w.u64(m.insertion_count);w.u64(m.insertion_bases);w.u64(m.unique_seeds);w.u64(m.anchor_seeds);
 for(auto v:m.intron_motif_counts)w.u64(v);w.enumeration(m.motif_strand);w.u8(m.has_splice);
}
void metrics(Reader& r,AlignmentMetrics& m){
 m.score=r.integer<Score>();m.matches=r.u64();m.mismatches=r.u64();m.mapped_length=r.u64();m.extension_length=r.u64();
 m.gap_count=r.u64();m.gap_bases=r.u64();m.deletion_count=r.u64();m.deletion_bases=r.u64();
 m.insertion_count=r.u64();m.insertion_bases=r.u64();m.unique_seeds=r.u64();m.anchor_seeds=r.u64();
 for(auto& v:m.intron_motif_counts)v=r.u64();r.enumeration(m.motif_strand);m.has_splice=r.u8();
}
}
std::size_t encodeKey(const MappingRead& r,std::span<std::byte> bytes){
 Writer w{bytes};w.u64(r.mates.size());
 for(const auto& m:r.mates){w.u64(m.original_length);w.u64(m.clipped_length);
 const auto& c=m.clipping;w.u64(c.fixed_5p);w.u64(c.fixed_3p);w.u64(c.adapter_5p);w.u64(c.adapter_3p);
 w.u64(c.after_adapter_5p);w.u64(c.after_adapter_3p);w.u64(c.total_5p);w.u64(c.total_3p);
 w.id(m.combined_forward_interval.begin);w.id(m.combined_forward_interval.end);w.u8(m.reverse_complemented_in_combined);}
 for(const auto& a:r.encoded){w.u64(a.size());if(a.size()>bytes.size()-w.n){w.ok=false;break;}
 for(auto v:a)w.enumeration(v);}
 w.u64(r.budget.mismatch_limit);w.u64(r.budget.legacy_Lread);w.u64(r.budget.legacy_original_pair_length);w.u64(r.budget.biological_bases);w.u8(r.revert_strand);
 return w.ok?w.n:0;
}
std::size_t encodeCandidates(const CandidateSet& c,std::span<std::byte> bytes){
 if(!c.markers.diagnostics.empty())return 0;
 Writer w{bytes};w.id(c.generation);w.optionalId(c.best);w.u64(c.markers.legacy_map_marker);w.u8(c.markers.normal_early_stop);
 w.u64(c.candidates.size());
 for(const auto& a:c.candidates){
 w.id(a.id);w.id(a.window);w.id(a.chromosome);w.enumeration(a.orientation);w.enumeration(a.original_read_orientation);
 w.u8(a.single_mate.has_value());if(a.single_mate)w.enumeration(*a.single_mate);
 w.id(a.read_start);w.id(a.original_read_start);w.u64(a.read_length);w.id(a.genome_start);w.u64(a.genome_length);w.u64(a.chromosome_start);
 w.u64(a.blocks.size());for(const auto& b:a.blocks){w.id(b.read_start);w.id(b.genome_start);w.u64(b.length);w.enumeration(b.mate);w.optionalId(b.sjdb);if(!w.ok)return 0;}
 w.u64(a.boundaries.size());for(const auto& b:a.boundaries){w.enumeration(b.kind);w.enumeration(b.motif);w.u8(b.annotation);w.enumeration(b.strand);w.u64(b.shift_left);w.u64(b.shift_right);if(!w.ok)return 0;}
 metrics(w,a.metrics);if(!w.ok)return 0;
 }
 w.u64(c.windows.size());for(const auto& v:c.windows){w.id(v.window);w.u64(v.ordered.size());for(auto id:v.ordered){w.id(id);if(!w.ok)return 0;}}
 return w.ok?w.n:0;
}
bool decodeCandidates(std::span<const std::byte> bytes,CandidateSet& c){
 Reader r{bytes};c=CandidateSet{};r.id(c.generation);r.optionalId(c.best);c.markers.legacy_map_marker=r.u64();c.markers.normal_early_stop=r.u8();
 r.count(c.candidates);if(!r.ok)return false;
 for(auto& a:c.candidates){r.id(a.id);r.id(a.window);r.id(a.chromosome);r.enumeration(a.orientation);r.enumeration(a.original_read_orientation);
 if(r.u8()){MateId mate{};r.enumeration(mate);a.single_mate=mate;}
 r.id(a.read_start);r.id(a.original_read_start);a.read_length=r.u64();r.id(a.genome_start);a.genome_length=r.u64();a.chromosome_start=r.u64();
 r.count(a.blocks);if(!r.ok)return false;for(auto& b:a.blocks){r.id(b.read_start);r.id(b.genome_start);b.length=r.u64();r.enumeration(b.mate);r.optionalId(b.sjdb);}
 r.count(a.boundaries);if(!r.ok)return false;for(auto& b:a.boundaries){r.enumeration(b.kind);r.enumeration(b.motif);b.annotation=r.u8();r.enumeration(b.strand);b.shift_left=r.u64();b.shift_right=r.u64();}
 metrics(r,a.metrics);if(!r.ok)return false;
 }
 r.count(c.windows);if(!r.ok)return false;for(auto& v:c.windows){r.id(v.window);r.count(v.ordered);if(!r.ok)return false;for(auto& id:v.ordered)r.id(id);}
 return r.ok&&r.n==bytes.size();
}
bool equalCandidates(const CandidateSet& a,const CandidateSet& b){
 if(a.generation.value!=b.generation.value||a.best.has_value()!=b.best.has_value()||(a.best&&a.best->value!=b.best->value)||
 a.markers.legacy_map_marker!=b.markers.legacy_map_marker||a.markers.normal_early_stop!=b.markers.normal_early_stop||
 a.markers.diagnostics.size()!=b.markers.diagnostics.size()||a.candidates.size()!=b.candidates.size()||a.windows.size()!=b.windows.size())return false;
 for(std::size_t i=0;i<a.markers.diagnostics.size();++i){const auto& x=a.markers.diagnostics[i];const auto& y=b.markers.diagnostics[i];
 if(x.level!=y.level||x.stage!=y.stage||x.source!=y.source||x.line!=y.line||x.code!=y.code||x.message!=y.message)return false;}
 for(std::size_t i=0;i<a.candidates.size();++i){const auto& x=a.candidates[i];const auto& y=b.candidates[i];
 if(x.id.value!=y.id.value||x.window.value!=y.window.value||x.chromosome.value!=y.chromosome.value||x.orientation!=y.orientation||x.original_read_orientation!=y.original_read_orientation||
 x.single_mate!=y.single_mate||x.read_start.value!=y.read_start.value||x.original_read_start.value!=y.original_read_start.value||x.read_length!=y.read_length||x.genome_start.value!=y.genome_start.value||x.genome_length!=y.genome_length||x.chromosome_start!=y.chromosome_start||x.blocks.size()!=y.blocks.size()||x.boundaries.size()!=y.boundaries.size())return false;
 for(std::size_t j=0;j<x.blocks.size();++j){const auto& u=x.blocks[j];const auto& v=y.blocks[j];if(u.read_start.value!=v.read_start.value||u.genome_start.value!=v.genome_start.value||u.length!=v.length||u.mate!=v.mate||u.sjdb.has_value()!=v.sjdb.has_value()||(u.sjdb&&u.sjdb->value!=v.sjdb->value))return false;}
 for(std::size_t j=0;j<x.boundaries.size();++j){const auto& u=x.boundaries[j];const auto& v=y.boundaries[j];if(u.kind!=v.kind||u.motif!=v.motif||u.annotation!=v.annotation||u.strand!=v.strand||u.shift_left!=v.shift_left||u.shift_right!=v.shift_right)return false;}
 const auto& u=x.metrics;const auto& v=y.metrics;
 if(u.score!=v.score||u.matches!=v.matches||u.mismatches!=v.mismatches||u.mapped_length!=v.mapped_length||u.extension_length!=v.extension_length||u.gap_count!=v.gap_count||u.gap_bases!=v.gap_bases||u.deletion_count!=v.deletion_count||u.deletion_bases!=v.deletion_bases||u.insertion_count!=v.insertion_count||u.insertion_bases!=v.insertion_bases||u.unique_seeds!=v.unique_seeds||u.anchor_seeds!=v.anchor_seeds||u.intron_motif_counts!=v.intron_motif_counts||u.motif_strand!=v.motif_strand||u.has_splice!=v.has_splice)return false;
 }
 for(std::size_t i=0;i<a.windows.size();++i){if(a.windows[i].window.value!=b.windows[i].window.value||a.windows[i].ordered.size()!=b.windows[i].ordered.size())return false;
 for(std::size_t j=0;j<a.windows[i].ordered.size();++j)if(a.windows[i].ordered[j].value!=b.windows[i].ordered[j].value)return false;}
 return true;
}
}
