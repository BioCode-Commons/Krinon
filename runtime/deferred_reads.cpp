#include "deferred_reads.hpp"

#include <stdexcept>
#include <type_traits>

namespace krinon::star2711b {
namespace {

template<class T> void write(std::FILE* f,const T& v) {
    static_assert(std::is_trivially_copyable_v<T>);
    if (std::fwrite(&v,sizeof(v),1,f)!=1) throw std::runtime_error("cannot save BySJout reads");
}
template<class T> T read(std::FILE* f) {
    static_assert(std::is_trivially_copyable_v<T>);
    T v;
    if (std::fread(&v,sizeof(v),1,f)!=1) throw std::runtime_error("incomplete BySJout reads");
    return v;
}
void put(std::FILE* f,const std::string& s) {
    write(f,s.size());
    if (std::fwrite(s.data(),1,s.size(),f)!=s.size()) throw std::runtime_error("cannot save BySJout sequence");
}
std::string get(std::FILE* f) {
    std::string s(read<std::size_t>(f),'\0');
    if (std::fread(s.data(),1,s.size(),f)!=s.size()) throw std::runtime_error("incomplete BySJout sequence");
    return s;
}

} // namespace

void DeferredReads::save(const RawFragment& raw,const OutputBatch& batch) {
    if (!file_) {
        file_.reset(std::tmpfile());
        if (!file_) throw std::runtime_error("cannot create BySJout file");
    }
    auto* f=file_.get();
    if (!open_batch_) {
        ++batches_;
        open_batch_=true;
        write(f,batch.batch);
        write(f,!batch.barcodes.reads.empty());
        write(f,!batch.barcodes.smart.empty());
        write(f,!batch.originals.reads.empty());
        write(f,!batch.originals.tags.empty());
        write(f,raw.layout);
    }
    write(f,true);
    write(f,raw.id.file_group);
    write(f,raw.id.ordinal);
    write(f,raw.format);
    for (const auto& m : raw.mates) if (m) {
        put(f,m->header);
        put(f,m->sequence);
        put(f,m->quality.value());
    }
    if (!batch.originals.tags.empty()) {
        const auto& tags=batch.originals.tags.at(raw.id.ordinal-batch.originals.first);
        for (const auto& s : tags) put(f,s);
    }
    if (!batch.barcodes.smart.empty()) write(f,batch.barcodes.smart.at(raw.id.ordinal-batch.barcodes.first));
    if (!batch.barcodes.reads.empty()) {
        const auto& tag=batch.barcodes.reads.at(raw.id.ordinal-batch.barcodes.first);
        put(f,tag.sequence);
        put(f,tag.quality);
        write(f,tag.label);
    }
}

void DeferredReads::endBatch() {
    if (open_batch_) write(file_.get(),false);
    open_batch_=false;
}

void DeferredReads::rewind() {
    if (file_ && std::fseek(file_.get(),0,SEEK_SET)) throw std::runtime_error("cannot rewind BySJout file");
}

std::optional<ReadBatch> DeferredReads::next() {
    if (!batches_) return {};
    --batches_;
    auto* f=file_.get();
    ReadBatch batch{};
    batch.id=read<BatchId>(f);
    const bool barcodes=read<bool>(f),smart=read<bool>(f),originals=read<bool>(f);
    const bool tags=read<bool>(f);
    const auto layout=read<Layout>(f);
    while (read<bool>(f)) {
        auto& raw=batch.fragments.emplace_back();
        raw.layout=layout;
        raw.id.file_group=read<std::uint32_t>(f);
        raw.id.ordinal=read<std::uint64_t>(f);
        raw.format=read<FastxFormat>(f);
        if (batch.fragments.size()==1)
            batch.barcodes.first=batch.originals.first=raw.id.ordinal;
        const auto offset=raw.id.ordinal-batch.originals.first;
        if (originals) batch.originals.reads.resize(offset+1);
        for (unsigned m=0;m<(layout==Layout::PE ? 2u : 1u);++m) {
            auto& mate=raw.mates[m].emplace();
            mate.header=get(f);
            mate.sequence=get(f);
            mate.quality=get(f);
            if (originals) batch.originals.reads[offset][m]={mate.header,mate.sequence,*mate.quality};
        }
        if (tags) {
            batch.originals.tags.resize(offset+1);
            for (auto& tag : batch.originals.tags[offset]) tag=get(f);
        }
        // RNA quality totals were already included with the original batch.
        if (smart) {
            batch.barcodes.smart.resize(offset+1);
            batch.barcodes.smart[offset]=read<SmartRead>(f);
        }
        if (barcodes) {
            batch.barcodes.reads.resize(offset+1);
            batch.barcodes.reads[offset]={get(f),get(f),read<std::uint32_t>(f)};
        }
    }
    return batch;
}

} // namespace krinon::star2711b
