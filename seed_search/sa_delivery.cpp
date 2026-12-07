#include "krinon_packed_search.hpp"
#include "krinon_search.hpp"
#include "interleaved_delivery.hpp"
#include "full_unique.hpp"
#include "anchor_unique.hpp"
#include "anchor_pair.hpp"
#include "splice_pair.hpp"
#include "sa_delivery.hpp"
#include "sa_delivery_native.hpp"

#include <atomic>
#include <chrono>
#include <array>
#include <limits>
#include <utility>

namespace krinon::star2711b {
namespace {
Failure seedError(ErrorKind kind, std::string message) {
    return {kind, Stage::Seed, {}, 1, std::move(message)};
}

std::uint64_t next_source_id() {
    static std::atomic<std::uint64_t> next{1};
    // Opaque IDs need uniqueness, not a process-wide per-read ordering.
    // Amortize the shared cache-line update across each worker's local block.
    thread_local std::uint64_t current = 0, end = 0;
    if (current == end) {
        current = next.fetch_add(4096, std::memory_order_relaxed);
        end = current+4096;
    }
    return current++;
}

struct SuffixSeedResources {
    std::shared_ptr<const SuffixArrayIndex> index;
    std::shared_ptr<const GenomeReferenceData> reference;
    std::shared_ptr<const std::vector<std::uint32_t>> chromosome_bins;
};

class SuffixSeedOccurrenceSource;

class SuffixSeedHitCursor final : public ISeedHitCursor {
public:
    SuffixSeedHitCursor(std::unique_ptr<const SuffixSeedOccurrenceSource> source,
                      std::size_t piece_index);
    Status next(std::uint64_t max_hits, SeedHitPage& out) override;
private:
    std::unique_ptr<const SuffixSeedOccurrenceSource> source_;
    std::size_t piece_index_;
    std::uint64_t rank_;
    std::uint64_t emitted_ = 0;
};

class SuffixSeedOccurrenceSource final : public ISeedOccurrenceSource {
public:
    struct ProjectedHit {
        ChromosomeId chromosome;
        Orientation orientation;
        std::array<SeedHitBlock, 2> blocks;
        std::uint8_t block_count;
    };
    SuffixSeedOccurrenceSource(std::shared_ptr<const SuffixSeedResources> resources,
        SeedDeliveryContract delivery)
        : resources_(std::move(resources)), index_(resources_->index.get()),
          reference_(resources_->reference.get()),
          chromosome_bins_(resources_->chromosome_bins.get()) {
        identity_ = OccurrenceSourceIdentity{
            OccurrenceSourceId{}, {},
            reference_->view().generation, std::string(reference_->semanticId()),
            std::move(delivery)};
    }
    // Called only before publication. Published sources and cursors remain
    // immutable, including after the workspace is destroyed.
    void reset(const MappingRead& read) {
        identity_.source = OccurrenceSourceId{next_source_id()};
        identity_.fragment = read.fragment;
        read_length_ = read.budget.legacy_Lread;
        revert_strand_ = read.revert_strand;
    }
    SuffixSeedSearchResult native;
    const OccurrenceSourceIdentity& identity() const noexcept override { return identity_; }
    bool borrowNativeView(SuffixSeedNativeView& out) const noexcept override {
        out = {index_, reference_, native.pieces, read_length_, revert_strand_};
        return true;
    }
    Result<std::unique_ptr<ISeedHitCursor>> open(OccurrenceHandle handle) const override {
        // Explicit cursors retain just the selected seed. Synchronous mapping
        // visitors use this source directly and allocate no cursor snapshot.
        auto retained = std::make_unique<SuffixSeedOccurrenceSource>(resources_, identity_.delivery);
        retained->identity_ = identity_;
        retained->read_length_ = read_length_;
        retained->revert_strand_ = revert_strand_;
        retained->native.pieces.push_back(native.pieces[handle.set.value]);
        return std::unique_ptr<ISeedHitCursor>(
            std::make_unique<SuffixSeedHitCursor>(std::move(retained), 0));
    }
    Status visit(OccurrenceHandle handle,
        const std::function<bool(const SeedHitView&)>& callback) const override {
        const auto& selected = native.pieces[handle.set.value];
        std::uint64_t emitted = 0;
        for (auto rank = selected.sa_begin; rank <= selected.sa_end; ++rank) {
            ProjectedHit hit;
            project(handle.set.value, rank, hit);
            if (hit.block_count && !callback(SeedHitView{
                    hit.chromosome, hit.orientation, emitted++,
                    std::span(hit.blocks).first(hit.block_count)}))
                break;
        }
        return std::monostate{};
    }
    Status visitBlocks(OccurrenceHandle handle,
        const std::function<bool(const SeedHitBlock&, Orientation)>& callback) const override {
        if (index_->suffixArray().bitWidth() == 33)
            return visitBlocksImpl<33, false>(handle, {}, callback);
        return visitBlocksImpl<0, false>(handle, {}, callback);
    }
    Status visitSelectedBlocks(OccurrenceHandle handle, const SeedBlockSelection& selection,
        const std::function<bool(const SeedHitBlock&, Orientation)>& callback) const override {
        if (index_->suffixArray().bitWidth() == 33)
            return visitBlocksImpl<33, true>(handle, selection, callback);
        return visitBlocksImpl<0, true>(handle, selection, callback);
    }
    template<unsigned Width, bool Selected> Status visitBlocksImpl(OccurrenceHandle handle,
        const SeedBlockSelection selection,
        const std::function<bool(const SeedHitBlock&, Orientation)>& callback) const {
        // STAR copies PC fields before walking the SA interval. Value locals
        // stay valid across the callback without reloading source metadata.
        const auto piece = native.pieces[handle.set.value];
        // A hint for the next native piece; anchor selection and hit caching
        // may skip it. This does not change delivery order or decoded ranks.
        if (handle.set.value+1 < native.pieces.size())
            index_->suffixArray().prefetchRank(native.pieces[handle.set.value+1].sa_begin);
        const auto real = reference_->storage().forward.size();
        const auto synthetic = reference_->synthetic().size();
        const auto combined = real+synthetic;
        const auto forward_synthetic = 2*real+40;
        const auto reverse_synthetic = forward_synthetic+synthetic+20;
        const auto real_end = 2*real+20;
        const auto reverse_origin = real_end-piece.length;
        const auto read_length = read_length_;
        const auto revert = revert_strand_;
        auto reader = index_->suffixArray().reader<Width>(piece.sa_begin);
        for (auto rank = piece.sa_begin; rank <= piece.sa_end; ++rank) {
            const auto position = reader.next();
            std::uint64_t start = 0;
            std::uint8_t strand = 0;
            if (position < real_end) {
                strand = position >= real;
                start = position + std::uint64_t(strand) * (reverse_origin - 2 * position);
            } else {
                std::uint64_t sa_offset = 0;
                if (position < reverse_synthetic) {
                    sa_offset = real+position-forward_synthetic;
                } else {
                    sa_offset = position-reverse_synthetic;
                    strand = 1;
                }
                start = strand == 0 ? sa_offset :
                    combined-(piece.length+sa_offset);
            }
            const auto orientation = Orientation(strand ^ piece.direction ^ revert);
            const auto read_start = piece.direction != strand ?
                read_length-(piece.length+piece.read_start) : piece.read_start;
            if (start < real) {
                if constexpr (Selected)
                    if (!selection.includes(GenomeOffset{start}, orientation)) continue;
                const SeedHitBlock block{ReadOffset{read_start}, GenomeOffset{start},
                    piece.length, piece.fragment == 0 ? MateId::First : MateId::Second, {}};
                if (!callback(block, orientation)) break;
            } else {
                ProjectedHit hit;
                hit.block_count = 0;
                projectJunction(piece, start, read_start, hit);
                for (unsigned i = 0; i < hit.block_count; ++i) {
                    if constexpr (Selected)
                        if (!selection.includes(hit.blocks[i].genome_start, orientation)) continue;
                    if (!callback(hit.blocks[i], orientation)) return std::monostate{};
                }
            }
        }
        return std::monostate{};
    }
    Status visitAnchors(OccurrenceHandle handle,
        const std::function<bool(GenomeOffset, Orientation)>& callback) const override {
        const auto piece = native.pieces[handle.set.value];
        const auto real = reference_->storage().forward.size();
        for (auto rank = piece.sa_begin; rank <= piece.sa_end; ++rank) {
            const auto [start, strand] = locate(piece, rank);
            const auto orientation = Orientation(strand ^ piece.direction ^ revert_strand_);
            if (start < real) {
                if (!callback(GenomeOffset{start}, orientation)) break;
            } else {
                ProjectedHit hit;
                hit.block_count = 0;
                projectJunction(piece, start, 0, hit);
                for (unsigned i = 0; i < hit.block_count; ++i)
                    if (!callback(hit.blocks[i].genome_start, orientation))
                        return std::monostate{};
            }
        }
        return std::monostate{};
    }
    Status visitBatch(OccurrenceHandle handle,
        const std::function<bool(std::span<const SeedHitView>)>& callback) const override {
        const auto& selected=native.pieces[handle.set.value];
        std::array<ProjectedHit,16> storage;
        std::array<SeedHitView,16> views;
        std::size_t count=0;
        std::uint64_t emitted=0;
        for (auto rank=selected.sa_begin;rank<=selected.sa_end;++rank) {
            auto& hit=storage[count];
            project(handle.set.value,rank,hit);
            if (!hit.block_count) continue;
            views[count++]={hit.chromosome,hit.orientation,emitted++,
                std::span(hit.blocks).first(hit.block_count)};
            if (count==views.size()) {
                if (!callback(views)) return std::monostate{};
                count=0;
            }
        }
        if (count) callback(std::span(views).first(count));
        return std::monostate{};
    }
    const SuffixSeedPiece& piece(std::size_t index) const { return native.pieces[index]; }
    std::span<const SuffixSeedPiece> pieces() const { return native.pieces; }
    std::uint64_t suffix(std::uint64_t rank) const { return index_->suffixArray()[rank]; }
    // As in STAR's stitchPieces/sjAlignSplit, valid SA hits and chromosome
    // tables are supplied by the bound index; no per-occurrence range checks.
    [[gnu::always_inline]] inline void appendBlock(const SuffixSeedPiece& piece,
        ProjectedHit& hit, std::uint64_t genome_start, std::uint64_t length,
        std::uint64_t read_offset, std::optional<JunctionId> junction) const {
        const auto& storage=reference_->storage();
        const auto bin=genome_start >> storage.chromosome_bin_bits;
        hit.chromosome=storage.metadata.chromosomes[(*chromosome_bins_)[bin]].id;
        hit.blocks[hit.block_count++]=SeedHitBlock{ReadOffset{read_offset},
            GenomeOffset{genome_start},length,
            piece.fragment==0 ? MateId::First : MateId::Second,junction};
    }
    [[gnu::noinline]] void projectJunction(const SuffixSeedPiece& piece,
        std::uint64_t forward_start, std::uint64_t read_start, ProjectedHit& hit) const {
        const auto overhang=reference_->sjdbOverhang();
        const auto synthetic_offset=forward_start-reference_->storage().forward.size();
        const auto stride=2*overhang+1;
        const auto within=synthetic_offset%stride;
        // This is STAR's alignment decision, not defensive validation.
        if (within>=overhang || within+piece.length<=overhang) return;
        const auto& junction=reference_->junctions()[synthetic_offset/stride];
        const auto donor_length=overhang-within;
        appendBlock(piece,hit,junction.donor_sequence_begin.value+within,
                    donor_length,read_start,junction.id);
        appendBlock(piece,hit,junction.acceptor_sequence_begin.value,
                    piece.length-donor_length,read_start+donor_length,junction.id);
    }
    [[gnu::always_inline]] inline std::pair<std::uint64_t, std::uint8_t>
    locate(const SuffixSeedPiece& piece, std::uint64_t rank) const {
        return locatePosition(piece, suffix(rank));
    }
    [[gnu::always_inline]] inline std::pair<std::uint64_t, std::uint8_t>
    locatePosition(const SuffixSeedPiece& piece, std::uint64_t position) const {
        const auto real = reference_->storage().forward.size();
        const auto synthetic = reference_->synthetic().size();
        const auto combined = real+synthetic;
        const auto forward_synthetic = 2*real+40;
        const auto reverse_synthetic = forward_synthetic+synthetic+20;
        std::uint64_t sa_offset = 0;
        std::uint8_t sa_strand = 0;
        if (position < real) sa_offset = position;
        else if (position < 2*real+20) {
            sa_offset = synthetic+position-(real+20);
            sa_strand = 1;
        } else if (position < reverse_synthetic) {
            sa_offset = real+position-forward_synthetic;
        } else {
            sa_offset = position-reverse_synthetic;
            sa_strand = 1;
        }
        const auto forward_start = sa_strand == 0 ? sa_offset :
            combined-(piece.length+sa_offset);
        return {forward_start, sa_strand};
    }
    [[gnu::always_inline]] inline void project(std::size_t piece_index, std::uint64_t rank, ProjectedHit& hit) const {
        const auto& piece = native.pieces[piece_index];
        const auto [forward_start, sa_strand] = locate(piece, rank);
        const auto real = reference_->storage().forward.size();
        const auto reverse_read_coordinates = piece.direction != sa_strand;
        const auto read_start = reverse_read_coordinates ?
            read_length_-(piece.length+piece.read_start) : piece.read_start;
        auto orientation = sa_strand ^ piece.direction;
        if (revert_strand_) orientation ^= 1;
        hit.chromosome = ChromosomeId{0};
        hit.orientation = orientation == 0 ? Orientation::Forward : Orientation::Reverse;
        hit.block_count = 0;
        if (forward_start>=real) return projectJunction(piece,forward_start,read_start,hit);
        appendBlock(piece,hit,forward_start,piece.length,read_start,{});
    }
private:
    friend class SuffixSeedHitCursor;
    // Each workspace owns a separate lease control block. Sources/cursors can
    // outlive that workspace, without every worker contending on the global
    // index/reference shared_ptr reference counters for every read.
    std::shared_ptr<const SuffixSeedResources> resources_;
    const SuffixArrayIndex* index_;
    const GenomeReferenceData* reference_;
    const std::vector<std::uint32_t>* chromosome_bins_;
    std::uint64_t read_length_;
    bool revert_strand_;
    OccurrenceSourceIdentity identity_;
};

SuffixSeedHitCursor::SuffixSeedHitCursor(
    std::unique_ptr<const SuffixSeedOccurrenceSource> source,
    std::size_t piece_index)
    : source_(std::move(source)), piece_index_(piece_index),
      rank_(source_->piece(piece_index).sa_begin) {}

Status SuffixSeedHitCursor::next(std::uint64_t max_hits, SeedHitPage& out) {
    if (max_hits == 0)
        return seedError(ErrorKind::Config, "seed hit page size must be positive");
    out.hits.clear();
    const auto& piece = source_->piece(piece_index_);
    while (rank_ <= piece.sa_end && out.hits.size() < max_hits) {
        SuffixSeedOccurrenceSource::ProjectedHit projected;
        source_->project(piece_index_, rank_++, projected);
        if (projected.block_count) {
            SeedHit owned{projected.chromosome, projected.orientation,
                          emitted_++, {}};
            owned.blocks.assign(projected.blocks.begin(),
                                projected.blocks.begin()+projected.block_count);
            out.hits.push_back(std::move(owned));
        }
    }
    out.end = rank_ > piece.sa_end;
    return std::monostate{};
}

class SuffixSeedWorkspace final : public StageWorkspace {
public:
    SuffixSeedWorkspace(WorkspaceIdentity identity, SuffixSeedResources resources)
        : resources(std::make_shared<const SuffixSeedResources>(std::move(resources))),
          identity_(std::move(identity)) {}
    const std::shared_ptr<const SuffixSeedResources> resources;
    const WorkspaceIdentity& identity() const noexcept override { return identity_; }
    void reset() noexcept override {}
private:
    WorkspaceIdentity identity_;
};

class SuffixSeedFinder final : public ISeedFinder {
public:
    SuffixSeedFinder(std::shared_ptr<const SuffixArrayIndex> index,
        std::shared_ptr<const GenomeReferenceData> reference,
        std::shared_ptr<const SeedSearchPlan> plan,
        std::unique_ptr<const ISuffixSeedSearch> search, std::string backend_id)
        : index_(std::move(index)), reference_(std::move(reference)),
          plan_(std::move(plan)),
          search_(std::move(search)),
          workspace_identity_{std::move(backend_id), 1,
              index_->identity().artifact_sha256+":"+
              std::string(reference_->semanticId())} {
        const auto& storage = reference_->storage();
        const auto& chromosomes = storage.metadata.chromosomes;
        auto bins = std::make_shared<std::vector<std::uint32_t>>(
            (storage.forward.size() >> storage.chromosome_bin_bits)+1);
        std::uint32_t chromosome = 0;
        for (std::size_t bin = 0; bin < bins->size(); ++bin) {
            const auto position = std::uint64_t(bin) << storage.chromosome_bin_bits;
            while (chromosome+1 < chromosomes.size() &&
                   position >= chromosomes[chromosome+1].start.value)
                ++chromosome;
            (*bins)[bin] = chromosome;
        }
        chromosome_bins_ = std::move(bins);
    }
    const KrinonSeedSearch* nativeSearch()const noexcept{return dynamic_cast<const KrinonSeedSearch*>(search_.get());}
    const GenomeReferenceData* nativeReference() const noexcept {return reference_.get();}
    const SeedConfig* nativeConfig() const noexcept {const auto* s=dynamic_cast<const KrinonSeedSearch*>(search_.get());return s?&s->config():nullptr;}
    bool usesNativeByte() const noexcept { return dynamic_cast<const KrinonSeedSearch*>(search_.get()) != nullptr; }
    bool usesPacked3() const noexcept { return dynamic_cast<const KrinonPackedSeedSearch*>(search_.get()) != nullptr; }
    std::string_view backendId() const noexcept override { return workspace_identity_.backend_id; }
    const SeedDeliveryContract& outputContract() const noexcept override {
        return plan_->delivery;
    }
    Result<std::unique_ptr<StageWorkspace>> createWorkspace(
        const CompatibilityLimits&, const WorkspaceBudget&) const override {
        return std::unique_ptr<StageWorkspace>(
            std::make_unique<SuffixSeedWorkspace>(workspace_identity_,
                SuffixSeedResources{index_, reference_, chromosome_bins_}));
    }
    Status find(const MappingRead& read, StageWorkspace& workspace,
                SeedBatch& out) const override { return findImpl(read,workspace,out,nullptr); }
    Status findImpl(const MappingRead& read, StageWorkspace& workspace, SeedBatch& out, FullUniqueProbe* probe, AnchorUniqueProbe* anchor=nullptr, bool pair=false, SplicePairProbe* splice=nullptr) const {
        auto* actual = static_cast<SuffixSeedWorkspace*>(&workspace);
        auto reclaimed = out.occurrences.reclaim(actual->resources.get());
        auto source = std::unique_ptr<SuffixSeedOccurrenceSource>(
            static_cast<SuffixSeedOccurrenceSource*>(reclaimed.release()));
        if (!source) source = std::make_unique<SuffixSeedOccurrenceSource>(actual->resources, plan_->delivery);
        source->reset(read);
        auto& native = source->native;
        native.splits.swap(out.splits);
        const auto status = splice ? static_cast<const KrinonSeedSearch*>(search_.get())->searchSplicePair(read,native,*splice) : anchor ? (pair?static_cast<const KrinonSeedSearch*>(search_.get())->searchAnchorPair(read,native,*anchor):static_cast<const KrinonSeedSearch*>(search_.get())->searchAnchorUnique(read,native,*anchor)) : probe ? static_cast<const KrinonSeedSearch*>(search_.get())->searchFullUnique(read,native,*probe) : search_->search(read,native);
        if (std::holds_alternative<Failure>(status))
            return std::get<Failure>(std::move(status));
        if((splice && splice->stop_on_accept && splice->accepted) || (probe && probe->stop_on_hit && probe->hit) || (anchor && (anchor->whole.hit || (anchor->stop_on_accept && anchor->accepted)))) {
            // FullUniqueHit is the joint result. Retain the same source lease
            // and its vector capacities for the next read; no second query or
            // physical text owner, and no per-hit source allocation churn.
            out.seeds.clear();out.native_trace.reset();out.markers={};
            out.generation=reference_->view().generation;out.delivery=plan_->delivery;
            out.splits.swap(native.splits);
            out.occurrences.publish(std::move(source),actual->resources.get());
            return std::monostate{};
        }
        const auto delivery_start=((probe&&probe->profile)||(anchor&&anchor->profile))?std::chrono::steady_clock::now():std::chrono::steady_clock::time_point{};
        out.seeds.clear();
        out.native_trace.reset();
        out.markers = {};
        out.generation = reference_->view().generation;
        out.splits.swap(native.splits);
        out.delivery = plan_->delivery;
        out.markers.legacy_map_marker = native.map_marker;
        out.markers.normal_early_stop = native.map_marker != 0;
        out.seeds.reserve(source->pieces().size());
        for (std::size_t i = 0; i < source->pieces().size(); ++i) {
            const auto& piece = source->piece(i);
            out.seeds.push_back(Seed{
                ReadRange{ReadOffset{piece.read_start},
                          ReadOffset{piece.read_start+piece.length}},
                piece.fragment == 0 ? MateId::First : MateId::Second,
                MatchMultiplicity{piece.multiplicity, CountPrecision::Exact},
                OccurrenceHandle{source->identity().source, OccurrenceSetId{i}}});
        }
        out.occurrences.publish(std::move(source), actual->resources.get());
        if(probe&&probe->profile&&probe->hit)probe->remaining_seed_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-delivery_start).count();
        if(anchor&&anchor->profile&&anchor->cut_reached){anchor->delivery_ns=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-delivery_start).count();anchor->remaining_seed_ns+=anchor->delivery_ns;}
        if(splice&&splice->old.profile&&splice->cut_reached){splice->delivery_ns=anchor->delivery_ns;splice->remaining_seed_ns+=splice->delivery_ns;}
        return std::monostate{};
    }
private:
    std::shared_ptr<const SuffixArrayIndex> index_;
    std::shared_ptr<const GenomeReferenceData> reference_;
    std::shared_ptr<const SeedSearchPlan> plan_;
    std::unique_ptr<const ISuffixSeedSearch> search_;
    WorkspaceIdentity workspace_identity_;
    std::shared_ptr<const std::vector<std::uint32_t>> chromosome_bins_;
};

} // namespace

struct InterleavedSeedSession::Impl {
    const KrinonSeedSearch* search;
    std::shared_ptr<const SuffixSeedResources> resources;
    SeedDeliveryContract delivery;
    std::unique_ptr<SuffixSeedOccurrenceSource> source;
    InterleavedSearchTask task;
    Impl(const KrinonSeedSearch* s,std::shared_ptr<const SuffixSeedResources> r,SeedDeliveryContract d):search(s),resources(std::move(r)),delivery(std::move(d)){}
};
std::array<std::size_t,3> interleavedSeedObjectSizes() noexcept {return {sizeof(SuffixSeedOccurrenceSource),sizeof(InterleavedSeedSession),sizeof(InterleavedSeedSession::Impl)};}
InterleavedSeedSession::InterleavedSeedSession(std::unique_ptr<Impl> p):impl_(std::move(p)){}
InterleavedSeedSession::~InterleavedSeedSession()=default;
void InterleavedSeedSession::cancel()noexcept{impl_->task.reset();impl_->source.reset();}
Status InterleavedSeedSession::start(InterleavedFrame& frame,const MappingRead& read,SeedBatch& out,AnchorUniqueProbe& probe){
    auto& p=*impl_;p.task.reset();
    auto reclaimed=out.occurrences.reclaim(p.resources.get());
    p.source.reset(static_cast<SuffixSeedOccurrenceSource*>(reclaimed.release()));
    if(!p.source)p.source=std::make_unique<SuffixSeedOccurrenceSource>(p.resources,p.delivery);
    p.source->reset(read);auto& native=p.source->native;native.splits.swap(out.splits);
    // Fixed upper capacities for the default binding, before the read starts.
    native.pieces.reserve(1000);native.splits.reserve(10);
    for(auto& prefixes:native.prefixes)prefixes.reserve(6);
    out.seeds.reserve(1000);
    p.task=p.search->searchInterleaved(frame,read,native,probe);
    if(!p.task)return seedError(ErrorKind::Capacity,"interleaved coroutine frame exceeds fixed storage");
    return std::monostate{};
}
bool InterleavedSeedSession::advance(){impl_->task.advance();return impl_->task.done();}
Status InterleavedSeedSession::finish(SeedBatch& out,const AnchorUniqueProbe& probe){
    auto& p=*impl_;const auto status=p.task.result();p.task.reset();if(std::holds_alternative<Failure>(status)){p.source.reset();return status;}
    auto& source=p.source;auto& native=source->native;
    out.seeds.clear();out.native_trace.reset();out.markers={};out.generation=p.resources->reference->view().generation;
    out.splits.swap(native.splits);out.delivery=p.delivery;
    if(!probe.whole.hit&&!(probe.stop_on_accept&&probe.accepted)){
        out.markers.legacy_map_marker=native.map_marker;out.markers.normal_early_stop=native.map_marker!=0;
        for(std::size_t i=0;i<source->pieces().size();++i){const auto& piece=source->piece(i);
            out.seeds.push_back(Seed{{{piece.read_start},{piece.read_start+piece.length}},piece.fragment==0?MateId::First:MateId::Second,{piece.multiplicity,CountPrecision::Exact},{source->identity().source,OccurrenceSetId{i}}});
        }
    }
    out.occurrences.publish(std::move(source),p.resources.get());return std::monostate{};
}
Result<std::unique_ptr<InterleavedSeedSession>> makeInterleavedSeedSession(const ISeedFinder& finder,StageWorkspace& workspace){
    const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);auto* w=dynamic_cast<SuffixSeedWorkspace*>(&workspace);
    if(!f||!f->nativeSearch()||!w)return seedError(ErrorKind::Config,"interleaved search requires actual native byte source");
    return std::make_unique<InterleavedSeedSession>(std::make_unique<InterleavedSeedSession::Impl>(f->nativeSearch(),w->resources,f->outputContract()));
}

const GenomeReferenceData* nativeByteReference(const ISeedFinder& finder) noexcept {
 const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);return f&&f->usesNativeByte()?f->nativeReference():nullptr;
}
const SeedConfig* nativeByteSeedConfig(const ISeedFinder& finder) noexcept {
 const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);return f?f->nativeConfig():nullptr;
}
bool isNativeByteSuffixSeedFinder(const ISeedFinder& finder) noexcept {
 const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);return f&&f->usesNativeByte();
}
Status findFullUnique(const ISeedFinder& finder,const MappingRead& read,StageWorkspace& workspace,SeedBatch& out,FullUniqueProbe& probe) {
 const auto before=probe.profile?std::chrono::steady_clock::now():std::chrono::steady_clock::time_point{};
 const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);const bool supported=f&&f->usesNativeByte();
 if(probe.profile)probe.dispatch_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-before).count();
 if(!supported) {probe.hit.reset();probe.reason=FullUniqueReason::Unsupported;return finder.find(read,workspace,out);}
 return f->findImpl(read,workspace,out,&probe);
}

Status findAnchorUnique(const ISeedFinder& finder,const MappingRead& read,StageWorkspace& workspace,SeedBatch& out,AnchorUniqueProbe& probe) {
 const auto before=probe.profile?std::chrono::steady_clock::now():std::chrono::steady_clock::time_point{};
 const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);const bool supported=f&&f->usesNativeByte();
 if(probe.profile)probe.dispatch_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-before).count();
 if(!supported){probe.accepted=false;probe.whole.hit.reset();probe.reason=AnchorUniqueReason::Unsupported;return finder.find(read,workspace,out);}
 return f->findImpl(read,workspace,out,nullptr,&probe);
}
Status findAnchorPair(const ISeedFinder& finder,const MappingRead& read,StageWorkspace& workspace,SeedBatch& out,AnchorUniqueProbe& probe) {
 const auto before=probe.profile?std::chrono::steady_clock::now():std::chrono::steady_clock::time_point{};
 const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);const bool supported=f&&f->usesNativeByte();
 if(probe.profile)probe.dispatch_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-before).count();
 if(!supported){probe.accepted=false;probe.whole.hit.reset();probe.reason=AnchorUniqueReason::Unsupported;return finder.find(read,workspace,out);}
 return f->findImpl(read,workspace,out,nullptr,&probe,true);
}

Status findSplicePair(const ISeedFinder& finder,const MappingRead& read,StageWorkspace& workspace,SeedBatch& out,SplicePairProbe& probe) {
 const auto at=probe.old.profile?std::chrono::steady_clock::now():std::chrono::steady_clock::time_point{};
 const auto* f=dynamic_cast<const SuffixSeedFinder*>(&finder);const bool supported=f&&f->usesNativeByte();
 if(probe.old.profile)probe.dispatch_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-at).count();
 if(!supported){probe.reason=SplicePairReason::Unsupported;return finder.find(read,workspace,out);}
 return f->findImpl(read,workspace,out,nullptr,&probe.old,true,&probe);
}

bool isPacked3SuffixSeedFinder(const ISeedFinder& finder) noexcept {
    const auto* actual=dynamic_cast<const SuffixSeedFinder*>(&finder);
    return actual && actual->usesPacked3();
}

std::shared_ptr<const ISeedFinder> makeSuffixSeedFinder(
    std::shared_ptr<const SuffixArrayIndex> index,
    std::shared_ptr<const GenomeReferenceData> reference,
    std::shared_ptr<const SeedSearchPlan> plan,
    std::unique_ptr<const ISuffixSeedSearch> search, std::string backend_id) {
    return std::make_shared<SuffixSeedFinder>(std::move(index), std::move(reference),
        std::move(plan), std::move(search), std::move(backend_id));
}

} // namespace krinon::star2711b
