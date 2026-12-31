#include "../../annotation/junction_database.hpp"
#include "../../runtime/reference_service.hpp"
#include "../../reference/genome.hpp"
#include "../../index/suffix_array_index.hpp"
#include "../../index/extension.hpp"
#include "../../index/junction_search.hpp"
#include "../../common/binary.hpp"
#include "../../common/file_identity.hpp"
#include "../../common/sha256.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

using namespace krinon::star2711b;

struct TestExtension final : IIndexExtension {
    explicit TestExtension(IndexExtensionIdentity identity) : value(std::move(identity)) {}
    const IndexExtensionIdentity& identity() const noexcept override { return value; }
    IndexExtensionIdentity value;
};

struct NaiveSuffixArrayBuilder final : ISuffixArrayBuilder {
    std::string_view algorithmId() const noexcept override { return "naive-test-v1"; }
    std::vector<std::uint32_t> build(
        std::span<const std::uint8_t> symbols) const override {
        std::vector<std::uint32_t> suffixes(symbols.size()+1);
        std::iota(suffixes.begin(), suffixes.end(), 0);
        std::sort(suffixes.begin(), suffixes.end(), [&](auto left, auto right) {
            return std::lexicographical_compare(symbols.begin()+left, symbols.end(),
                                                symbols.begin()+right, symbols.end());
        });
        return suffixes;
    }
};

template<class T> T checked(Result<T> result) {
    if (std::holds_alternative<Failure>(result))
        throw std::runtime_error(std::get<Failure>(result).message);
    return std::get<T>(std::move(result));
}

void checkJunctionStrands(const ReferenceView& reference, const AnnotationConfig& config) {
    const auto plus = Strand::Plus, minus = Strand::Minus, unknown = Strand::Unknown;
    auto check = [&](std::uint64_t begin, Strand first, Strand second, Strand expected,
                     std::size_t winner, std::uint8_t first_priority = 20) {
        const GenomeRange intron{GenomeOffset{begin}, GenomeOffset{begin+8}};
        const JunctionProposal proposals[]{
            {ChromosomeId{0}, intron, first, JunctionOrigin::Gtf, first_priority, 0, {}},
            {ChromosomeId{0}, intron, second, JunctionOrigin::Gtf, 20, 1, {}}};
        const auto db = checked(GenomeJunctionPreparer{}.prepare(proposals, reference, config));
        if (db.entries.size() != 1 || db.entries.front().strand != expected ||
            db.winning_proposal_indices != std::vector<std::uint64_t>{winner})
            throw std::runtime_error("incorrect SJDB strand or winner at " + std::to_string(begin));
    };
    check(460, plus, minus, minus, 1); // CT-AC
    check(460, minus, plus, minus, 0);
    check(468, minus, plus, plus, 1); // GT-AG
    check(468, plus, minus, plus, 0);
    check(460, plus, minus, plus, 0, 30);
    check(468, minus, plus, minus, 0, 30);
    check(460, unknown, plus, plus, 1);
    check(460, plus, plus, plus, 0); // no strand conflict
    check(460, unknown, unknown, minus, 0);
    check(476, plus, minus, unknown, 0); // noncanonical, retain the plus record
    check(476, minus, plus, unknown, 1);
}

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
        ("krinon-genome-smoke-" + std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count()));
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() { std::error_code error; std::filesystem::remove_all(path, error); }
    } cleanup{directory};
    try {
        Sha256 hash;
        hash.update("abc");
        if (hash.finish() !=
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
            throw std::runtime_error("SHA256 implementation failed known vector");
        std::filesystem::create_directories(directory);
        const auto fasta = directory / "tiny.fa", gtf = directory / "tiny.gtf";
        {
            std::ofstream out(fasta);
            out << ">chr1\n";
            for (int i = 0; i < 460; ++i) out << "ACGT"[i%4];
            out << "CTAAAAAC" "GTAAAAAG";
            for (int i = 476; i < 500; ++i) out << "ACGT"[i%4];
            out << '\n';
        }
        {
            std::ofstream out(gtf);
            out << "chr1\ttest\texon\t101\t140\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n"
                   "chr1\ttest\texon\t201\t240\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n"
                   "chr1\ttest\texon\t50\t60\t.\t-\t.\tgene_id \"minus\"; transcript_id \"minus\";\n"
                   "chr1\ttest\texon\t50\t60\t.\t+\t.\tgene_id \"plus\"; transcript_id \"plus\";\n";
        }
        GenomeReferenceService references;
        auto base = checked(references.buildBase(ReferenceBuildRequest{{fasta}, directory,
            BackendOptions{"krinon-reference-v1", 1,
                {OptionProvenance{"genomeChrBinNbits", {}, {"8"}, "test"}}}}));
        AnnotationConfig config{};
        config.sjdbGTFfile = gtf;
        config.sjdbGTFfeatureExon = "exon";
        config.sjdbGTFtagExonParentTranscript = "transcript_id";
        config.sjdbGTFtagExonParentGene = "gene_id";
        config.sjdbOverhang = 16;
        config.limitSjdbInsertNsj = 100;
        checkJunctionStrands(base.lease->view(), config);
        auto annotated = checked(references.applyAnnotations(base.lease,
            ReferenceAnnotationRequest{config, directory}));
        {
            std::ifstream rows(directory / "exonGeTrInfo.tab");
            std::string count, plus, minus;
            std::getline(rows, count);
            std::getline(rows, plus);
            std::getline(rows, minus);
            if (count != "4" || plus != "49\t59\t1\t2\t2" || minus != "49\t59\t2\t1\t1")
                throw std::runtime_error("coincident exon rows are not ordered by STAR's five columns");
        }
        auto reference = std::dynamic_pointer_cast<const GenomeReferenceData>(annotated.lease);
        if (!reference || reference->junctions().size() != 1 ||
            reference->synthetic().size() != 33)
            throw std::runtime_error("GTF junction did not enter reference");
        const auto genome=reference->starGenome();
        if (genome.data()!=reference->storage().forward.data() ||
            reference->synthetic().data()!=genome.data()+reference->storage().forward.size() ||
            reference->storage().sequence_storage->size()!=genome.size()+40)
            throw std::runtime_error("reference views do not share a single guarded owner");
        const auto copied=*reference;
        if (copied.starGenome().data()!=genome.data() ||
            copied.storageLease()->sequence_storage!=reference->storageLease()->sequence_storage)
            throw std::runtime_error("copying a reference duplicated sequence storage");
        const auto donor = reference->junctions()[0].donor_sequence_begin.value;
        const auto acceptor = reference->junctions()[0].acceptor_sequence_begin.value;
        for (int i = 0; i < 16; ++i) {
            if (reference->synthetic()[i] != reference->storage().forward[donor+i] ||
                reference->synthetic()[i+16] != reference->storage().forward[acceptor+i])
                throw std::runtime_error("inserted splice sequence differs from reference");
        }
        SearchIndexRequest request{"krinon-sa", directory / "index.sa",
            BackendOptions{"krinon-sa-v3", 3,
                {OptionProvenance{"genomeSAindexNbases", {}, {"6"}, "test"}}}};
        SuffixArrayIndexBackend backend;
        auto bounded = request;
        bounded.artifact = directory / "bounded.sa";
        bounded.options.values.push_back(
            OptionProvenance{"genomeSuffixLengthMax", {}, {"80"}, "test"});
        checked(backend.build(bounded, annotated.lease));
        checked(backend.load(bounded, annotated.lease));
        auto invalid = request;
        invalid.options.values.push_back(
            OptionProvenance{"genomeSuffixLengthMax", {}, {"5"}, "test"});
        if (!std::holds_alternative<Failure>(backend.build(invalid, annotated.lease)))
            throw std::runtime_error("suffix limit shorter than prefix was accepted");
        auto built = checked(backend.build(request, annotated.lease));
        auto loaded_reference = checked(references.loadBase(
            ReferenceRequest{directory, "krinon-reference-v1", {}}));
        auto loaded = checked(backend.load(request, loaded_reference.lease));
        auto index = std::dynamic_pointer_cast<const SuffixArrayIndex>(loaded);
        auto built_index = std::dynamic_pointer_cast<const SuffixArrayIndex>(built);
        if (!index || !built_index || index->identity().format_version != 4 ||
            index->suffixArray().bitWidth() >= 32 ||
            index->suffixArray().packedBytes().size() >=
                index->suffixArray().size()*sizeof(std::uint32_t) ||
            !std::ranges::equal(index->suffixArray(), built_index->suffixArray()))
            throw std::runtime_error("packed SA reload or compression differs");
        // Regenerate all search fields from the prefix table and compare
        // every bucket, including empty prefixes and the ranks next to N.
        auto fast=JunctionSearchTables::build(loaded,loaded_reference.lease,4);
        auto table=std::static_pointer_cast<const KrinonSearchExtension>(fast.extensions[0]);
        KrinonExtensionBackend builder(table->config());
        auto expected=std::static_pointer_cast<const KrinonSearchExtension>(
            checked(builder.build({},loaded,loaded_reference.lease)));
        if (!std::ranges::equal(table->lcp(),expected->lcp()))
            throw std::runtime_error("runtime LCP table differs");
        for (std::size_t i=0;i<(1ULL<<(2*table->config().kmer_bases));++i) {
            const auto a=table->entry(i), b=expected->entry(i);
            if (a.prefix!=b.prefix || a.begin!=b.begin || a.count!=b.count)
                throw std::runtime_error("runtime search bucket differs at "+std::to_string(i));
            for (unsigned j=0;j<table->config().samples_per_bucket;++j)
                if (table->sample(i,j)!=expected->sample(i,j))
                    throw std::runtime_error("runtime search sample differs");
        }
        // The sidecar records optional build provenance. Loading relies on the index itself.
        {
            std::ofstream bad_checksum(request.artifact.string()+".sha256");
            bad_checksum << std::string(64,'0') << '\n';
        }
        checked(backend.load(request, loaded_reference.lease));
        std::filesystem::remove(request.artifact.string()+".sha256");
        auto without_sidecar=std::dynamic_pointer_cast<const SuffixArrayIndex>(
            checked(backend.load(request, loaded_reference.lease)));
        if (!std::ranges::equal(index->suffixArray(),without_sidecar->suffixArray()))
            throw std::runtime_error("optional provenance changed loaded SA");
        {
            std::ofstream good_checksum(request.artifact.string()+".sha256");
            good_checksum << index->identity().artifact_sha256 << '\n';
        }
        const auto splice_position = 2 * reference->storage().forward.size() + 40;
        // SA ranks follow lexicographic suffix order independently of the numeric positions.
        if (!index || std::ranges::find(index->suffixArray(), splice_position) ==
            index->suffixArray().end())
            throw std::runtime_error("splice sequence missing from SAIS index");
        // Both builders must produce the same STAR-normalized index for the default loader.
        auto alternate_request = request;
        alternate_request.artifact = directory / "index.naive-test.sa";
        SuffixArrayIndexBackend alternate(std::make_shared<NaiveSuffixArrayBuilder>());
        checked(alternate.build(alternate_request, annotated.lease));
        auto alternate_loaded = std::dynamic_pointer_cast<const SuffixArrayIndex>(
            checked(backend.load(alternate_request, loaded_reference.lease)));
        if (!alternate_loaded || alternate_loaded->algorithmId() != "naive-test-v1" ||
            !std::ranges::equal(index->suffixArray(), alternate_loaded->suffixArray()) ||
            !std::ranges::equal(index->prefixRanges(), alternate_loaded->prefixRanges(),
                [](const PrefixRange& left, const PrefixRange& right) {
                    return left.code == right.code && left.begin == right.begin &&
                           left.end == right.end;
                }))
            throw std::runtime_error("suffix array builder substitution changed the index");
        // The current loader accepts a v2 artifact built from the same ranks.
        auto legacy_request = request;
        legacy_request.artifact = directory / "index.legacy-v2.sa";
        legacy_request.options.schema_id = "krinon-sa-v2";
        legacy_request.options.schema_version = 2;
        Sha256 legacy_options;
        legacy_options.update("krinon-sa-v2:");
        legacy_options.update("6:");
        legacy_options.update(std::to_string(std::numeric_limits<std::uint32_t>::max()));
        legacy_options.update(":");
        legacy_options.update(index->algorithmId());
        {
            std::ofstream out(legacy_request.artifact, std::ios::binary);
            out.write("KSAI", 4);
            binary::put32(out, 2);
            binary::put32(out, index->prefixBases());
            binary::put32(out, index->suffixLengthMax());
            binary::put64(out, index->physicalLength());
            binary::put64(out, index->suffixArray().size());
            binary::put64(out, index->prefixRanges().size());
            binary::putString(out, index->identity().reference_semantic_id);
            binary::putString(out, legacy_options.finish());
            binary::putString(out, std::string(index->algorithmId()));
            for (const auto position : index->suffixArray())
                binary::put32(out, position);
            for (const auto& prefix : index->prefixRanges()) {
                binary::put64(out, prefix.code);
                binary::put64(out, prefix.begin);
                binary::put64(out, prefix.end);
            }
            if (!out) throw std::runtime_error("cannot write legacy index fixture");
        }
        const auto legacy_file = checked(identifyFile(legacy_request.artifact));
        {
            std::ofstream checksum(legacy_request.artifact.string()+".sha256");
            checksum << legacy_file.sha256 << '\n';
        }
        auto legacy_loaded = std::dynamic_pointer_cast<const SuffixArrayIndex>(
            checked(backend.load(legacy_request, loaded_reference.lease)));
        if (!legacy_loaded || legacy_loaded->identity().format_version != 2 ||
            !std::ranges::equal(index->suffixArray(), legacy_loaded->suffixArray()))
            throw std::runtime_error("legacy v2 suffix array did not reload");
        auto extension = std::make_shared<TestExtension>(IndexExtensionIdentity{
            "lcp-test", "lcp-v1", 1, "extension-hash",
            loaded->identity().artifact_sha256,
            loaded->identity().reference_semantic_id, "option-hash"});
        const std::array<IndexExtensionLease, 1> matching{extension};
        auto bundle = checked(bindIndexExtensions(loaded, loaded_reference.lease, matching));
        if (bundle.findExtension("lcp-test") != extension)
            throw std::runtime_error("valid index extension did not bind");
        const std::array<IndexExtensionLease, 1> stale{
            std::make_shared<TestExtension>(IndexExtensionIdentity{
                "lcp-test", "lcp-v1", 1, "extension-hash", "stale-core",
                loaded->identity().reference_semantic_id, "option-hash"})};
        if (!std::holds_alternative<Failure>(
                bindIndexExtensions(loaded, loaded_reference.lease, stale)))
            throw std::runtime_error("stale index extension was accepted");
        std::fstream artifact(request.artifact, std::ios::in | std::ios::out | std::ios::binary);
        artifact.seekp(100); artifact.put(char(255)); artifact.close();
        if (!std::holds_alternative<Failure>(backend.load(request, loaded_reference.lease)))
            throw std::runtime_error("corrupted index was accepted");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
