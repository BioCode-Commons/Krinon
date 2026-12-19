#pragma once

#include "../common/directories.hpp"

#include "../annotation/config.hpp"
#include "../index/backend.hpp"
#include "../reference/genome.hpp"

#include <algorithm>
#include <optional>

namespace krinon::star2711b {

struct JunctionOptions {
    bool two_pass = false;
    std::optional<std::uint64_t> pass1_limit;
    std::optional<std::filesystem::path> discoveries;
    AnnotationConfig annotation{{}, "", "exon", "transcript_id", "gene_id",
        {"gene_name"}, {"gene_type", "gene_biotype"}, {}, 0, 1000000, "Basic"};

    std::vector<std::filesystem::path> fasta;
    bool annotate() const {
        return discoveries || annotation.sjdbGTFfile || !annotation.sjdbFileChrStartEnd.empty();
    }
    bool insert() const { return !fasta.empty() || annotate(); }
};

void insertRuntimeJunctions(const JunctionOptions&, const std::filesystem::path& out,
    unsigned threads, std::shared_ptr<const GenomeReferenceData>&, SearchIndexLease&);

// Both layouts run through their usual scheduler. Destroy all first-pass
// workers and index leases before preparing the second pass.
template<class Options, class Run>
auto runTwoPass(Options pass, Run run) -> decltype(run(pass)) {
    const auto dir = pass.outFileNamePrefix.value_or(pass.output_sam.string()+".") + "_STARpass1/";
    krinon::star2711b::createRunDirectories(dir);
    pass.junctions.two_pass = false;
    auto first = pass;
    first.output = {};
    first.quant = {};
    first.align.original = false;
    first.align.sj.enabled = true;
    first.align.sj.novel.reset();
    first.align.stitch.common.novel.reset();
    first.attributes.fastx = false;
    first.attributes.vcf.clear();
    first.attributes.wasp=false;
    first.align.chim.minimum=0;
    first.output.sam = false;
    first.outSAMorder = "Paired";
    first.outSAMunmappedWithin = false;
    first.outFileNamePrefix = dir;
    first.output_sam = dir + "Aligned.out.sam";
    if constexpr (requires { first.profile_stages; }) first.profile_stages = false;
    if (const auto n = first.junctions.pass1_limit)
        first.read_limit = std::min(first.read_limit.value_or(*n),*n);
    auto mapped = run(first);
    if (std::holds_alternative<Failure>(mapped)) return mapped;
    pass.junctions.discoveries = dir + "SJ.out.tab";
    return run(pass);
}

} // namespace krinon::star2711b
