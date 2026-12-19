#include "../common/directories.hpp"
#include "two_pass.hpp"
#include "../annotation/gtf_loader.hpp"
#include "../annotation/junction_file.hpp"
#include "../annotation/junction_database.hpp"
#include "../annotation/table_writer.hpp"
#include "../index/suffix_array_index.hpp"
#include "../reference/synthetic_junction.hpp"

#include <iostream>
#include <unordered_set>
#include <stdexcept>

namespace krinon::star2711b {
namespace {
template<class T> T take(Result<T> result) {
    if (auto* failure = std::get_if<Failure>(&result)) throw std::runtime_error(failure->message);
    return std::get<T>(std::move(result));
}

std::shared_ptr<const GenomeReferenceData> appendChromosomes(const GenomeReferenceData& base,
                                                             const GenomeStorage& extra) {
    auto storage=std::make_shared<GenomeStorage>(base.storage());
    auto& metadata=storage->metadata;
    std::unordered_set<std::string> names;
    for (const auto& chr : metadata.chromosomes) names.insert(chr.name);
    for (auto chr : extra.metadata.chromosomes) {
        if (!names.insert(chr.name).second) throw std::invalid_argument("duplicate reference name: "+chr.name);
        chr.id.value=metadata.chromosomes.size();
        chr.start.value+=storage->forward.size();
        metadata.chromosomes.push_back(std::move(chr));
    }
    auto sequence=std::make_shared<std::vector<BaseCode>>();
    sequence->reserve(storage->forward.size()+extra.forward.size());
    sequence->insert(sequence->end(),storage->forward.begin(),storage->forward.end());
    sequence->insert(sequence->end(),extra.forward.begin(),extra.forward.end());
    storage->sequence_storage=sequence;
    storage->forward=*sequence;
    metadata.real_genome_end.value=sequence->size();
    return std::make_shared<const GenomeReferenceData>(storage,
        std::vector<SjdbEntry>(base.junctions().begin(),base.junctions().end()),
        std::vector<BaseCode>(base.synthetic().begin(),base.synthetic().end()),base.sjdbOverhang());
}

} // namespace

void insertRuntimeJunctions(const JunctionOptions& options, const std::filesystem::path& out,
        unsigned threads, std::shared_ptr<const GenomeReferenceData>& reference, SearchIndexLease& index) {
    const bool append=!options.fasta.empty();
    if (append) {
        const auto& storage=reference->storage();
        auto extra=take(readGenomeFasta(options.fasta,storage.chromosome_bin_bits));
        reference=appendChromosomes(*reference,*extra);
    }
    const auto update=[&](std::shared_ptr<const GenomeReferenceData> updated) {
        BackendOptions opts{"",0,{{"runThreadN",{},{std::to_string(threads)},"derived"}}};
        index=take(SuffixArrayIndexBackend{}.updateAnnotations(index,updated,opts));
        reference=std::move(updated);
    };
    auto config=options.annotation;
    if (append && !options.annotate() && config.sjdbInsertSave!="All") {
        update(reference);
        return;
    }
    const auto old=reference->junctions();
    if (!old.empty() && config.sjdbOverhang && config.sjdbOverhang!=reference->sjdbOverhang())
        throw std::invalid_argument("--sjdbOverhang conflicts with the saved junction index");
    if (!config.sjdbOverhang) config.sjdbOverhang=old.empty() ? 100 : reference->sjdbOverhang();
    const auto& metadata=reference->storage().metadata;
    krinon::star2711b::createRunDirectories(out);
    std::vector<JunctionProposal> proposals;
    proposals.reserve(old.size());
    std::size_t c=0;
    for (const auto& j : old) {
        while (c+1<metadata.chromosomes.size() &&
               metadata.chromosomes[c+1].start.value<=j.reported_intron.begin.value) ++c;
        proposals.push_back({metadata.chromosomes[c].id,j.reported_intron,j.strand,
            JunctionOrigin::ExistingIndex,30,proposals.size(),{}});
    }
    if (config.sjdbGTFfile) {
        GtfAnnotationLoader loader;
        auto catalog=take(loader.load(config,reference->view()));
        auto gtf=take(loader.deriveJunctions(catalog,reference->view()));
        take(GtfTableWriter{}.writeLegacyTables(catalog,gtf,metadata,out));
        proposals.insert(proposals.end(),std::make_move_iterator(gtf.begin()),std::make_move_iterator(gtf.end()));
    }
    for (const auto& path : config.sjdbFileChrStartEnd) readJunctions(proposals,metadata,path,10);
    if (options.discoveries) readJunctions(proposals,metadata,*options.discoveries,0);
    // STAR applies the insertion limit to the final, deduplicated database.
    const auto limit=config.limitSjdbInsertNsj;
    config.limitSjdbInsertNsj=proposals.size();
    auto db=take(GenomeJunctionPreparer{}.prepare(proposals,reference->view(),config));
    if (db.entries.size()>limit)
        throw std::length_error("increase --limitSjdbInsertNsj to at least "+std::to_string(db.entries.size()));
    std::clog << "sjdb existing=" << old.size() << " combined=" << db.entries.size() << '\n';
    proposals.clear(); proposals.shrink_to_fit();
    const auto same=[](const SjdbEntry& a,const SjdbEntry& b) {
        return a.reported_intron.begin.value==b.reported_intron.begin.value &&
            a.reported_intron.end.value==b.reported_intron.end.value && a.strand==b.strand;
    };
    SuffixArrayIndexBackend backend;
    if (!std::equal(old.begin(),old.end(),db.entries.begin(),db.entries.end(),same)) {
        auto sequence=makeSyntheticJunctionSequence(db.entries,reference->storage().forward,db.overhang,metadata.chromosomes);
        auto updated=std::make_shared<const GenomeReferenceData>(reference->storageLease(),
            std::move(db.entries),std::move(sequence),db.overhang);
        update(std::move(updated));
    } else if (append) update(reference);
    take(writeJunctionDatabaseTables(reference->view(),out));
    if (config.sjdbInsertSave=="All") {
        take(saveGenomeReference(*reference,out));
        take(backend.save(*index,out/"index.sa"));
    }
}

} // namespace krinon::star2711b
