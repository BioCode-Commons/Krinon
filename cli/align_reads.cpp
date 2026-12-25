#include "../common/directories.hpp"
#include "align_reads.hpp"
#include "genome_load.hpp"
#include "bam_options.hpp"
#include "align_options.hpp"
#include "clip_options.hpp"
#include "solo.hpp"
#include "sam_options.hpp"
#include "input_options.hpp"
#include "align_single.hpp"
#include "align_paired.hpp"
#include "../runtime/single_alignment.hpp"
#include "../runtime/paired_alignment.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <optional>
#include <string>
#include <utility>
#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
using namespace krinon::star2711b;
using FileGroup = std::array<std::filesystem::path, 2>;

// Only a matching parser may advance the cursor. A single dash is a value
// for several STAR options, while a double dash starts the next option.
struct Argument {
    std::string_view flag;
    int argc;
    char** argv;
    int& next;

    bool more() const { return next < argc && !std::string_view(argv[next]).starts_with("--"); }
    std::string_view value() const {
        if (!more()) throw std::invalid_argument("missing value for " + std::string(flag));
        return argv[next++];
    }
};

struct AlignmentCommand {
    std::string genomeDir = "./GenomeDir/", outFileNamePrefix = "./";
    std::vector<std::string> readFilesIn;
    std::uint32_t runThreadN = 1;
    std::string backend = "pread", outSAMorder = "Paired";
    MappingBackendOptions mapping_backends;
    OverlapConfig overlap{};
    OutputOptions output;
    std::optional<std::uint64_t> limit;
    std::uint64_t output_buffer = 0;
    std::uint64_t reference_bytes = 0, index_bytes = 0;
    JunctionOptions junctions;
    QuantOptions quant;
    SamAttributes attributes;
    InputOptions input;
    ClipOptions clip;
    BamProcessing bam_jobs;
    AlignConfig align;
    GenomeLoad load = GenomeLoad::NoSharedMemory;
    bool disable_output = false;
    bool original_sam = false, original_quant = false, original_sj = false;
    bool explicit_backends = false;
    bool within = false, profile = false, runtime_profile = false;

    void parse(int argc, char** argv);
    bool parseInput(Argument);
    bool parseQuantification(Argument);
    bool parseReference(Argument);
    bool parseOutput(Argument);
    void prepareAlignment();
    void prepareInputs();
    void prepareOutputs();
    void prepareReadGroups(std::size_t group_count);
    int alignReads(std::vector<FileGroup> groups, std::string command);
    int execute(int argc, char** argv);
};

void AlignmentCommand::parse(int argc, char** argv) {
    for (int i = 1; i < argc;) {
        const std::string_view flag(argv[i++]);
        const Argument arg{flag, argc, argv, i};
        if (parseInput(arg) || parseQuantification(arg) || parseReference(arg) || parseOutput(arg))
            continue;
        if (flag == "--runMode") {
            const auto mode = arg.value();
            bam_jobs.standalone = mode == "inputAlignmentsFromBAM";
            if (!bam_jobs.standalone && mode != "alignReads")
                throw std::invalid_argument("unsupported --runMode");
        } else if (flag.starts_with("--outWig") || flag.starts_with("--bamRemoveDuplicates") ||
                   flag == "--inputBAMfile") {
            bam_jobs.parse(flag, argc, argv, i);
        } else if (flag == "--limitIObufferSize" || flag == "--limitOutSAMoneReadBytes" ||
                   flag == "--genomeFileSizes") {
            const auto bytes = [&](bool allow_zero = false) {
                std::uint64_t n = 0;
                const auto token = arg.value();
                const auto [end, ec] = std::from_chars(token.data(), token.data() + token.size(), n);
                if (ec != std::errc{} || end != token.end() || (!n && !allow_zero))
                    throw std::invalid_argument("invalid byte count for " + std::string(flag));
                return n;
            };
            if (flag == "--genomeFileSizes") {
                reference_bytes = bytes(true);
                index_bytes = reference_bytes ? bytes() : 0;
            } else if (flag == "--limitIObufferSize") {
                input.reads.limits.input_bytes = bytes();
                output_buffer = bytes();
            } else
                output.max_record = bytes();
        } else if (flag == "--runRNGseed") {
            const auto token = arg.value();
            std::int32_t seed = 0;
            const auto [p, e] = std::from_chars(token.data(), token.data() + token.size(), seed);
            if (e != std::errc{} || p != token.end()) throw std::invalid_argument("invalid --runRNGseed");
            align.random_seed = quant.transcripts.random_seed = std::uint32_t(seed);
        } else if (flag == "--runThreadN" || flag == "--threads") {
            const auto token = arg.value();
            const auto parsed = std::from_chars(token.data(), token.data() + token.size(), runThreadN);
            if (parsed.ec != std::errc{} || parsed.ptr != token.data() + token.size() || runThreadN == 0 ||
                runThreadN > 256)
                throw std::invalid_argument("--runThreadN must be between 1 and 256");
        } else if (flag == "--peOverlapNbasesMin" || flag == "--peOverlapMMp") {
            if (!parseOverlapOption(flag, arg.value(), overlap))
                throw std::invalid_argument("invalid value for " + std::string(flag));
        } else if (flag == "--seed-backend" || flag == "--window-backend" || flag == "--stitch-backend") {
            const auto selected = arg.value();
            if (selected != "star" && selected != "krinon")
                throw std::invalid_argument("backend must be star or krinon");
            explicit_backends = true;
            auto& destination = flag == "--seed-backend"     ? mapping_backends.seed
                                : flag == "--window-backend" ? mapping_backends.window
                                                             : mapping_backends.stitch;
            destination = selected;
        } else if (flag == "--io-backend") {
            backend = arg.value();
            if (backend != "pread" && backend != "mmap" && backend != "buffered")
                throw std::invalid_argument(
                    "--io-backend supports pread (mmap and buffered are compatibility aliases)");
        } else if (flag == "--profile-stages")
            profile = true;
        else if (flag == "--profile-runtime")
            runtime_profile = true;
        else if (parseAlignOption(align, flag, argc, argv, i))
            continue;
        else if (flag.starts_with("--outSAM") || flag == "--outReadsUnmapped" ||
                 flag == "--readNameSeparator")
            parseSamOption(attributes, flag, argc, argv, i);
        else
            throw std::invalid_argument("unsupported alignment option: " + std::string(flag));
    }
}

bool AlignmentCommand::parseInput(Argument arg) {
    const auto flag = arg.flag;
    if (flag == "--readMatesLengthsIn") {
        const auto mode = arg.value();
        if (mode != "Equal" && mode != "NotEqual")
            throw std::invalid_argument("invalid --readMatesLengthsIn");
        input.reads.limits.equal_mates = mode == "Equal";
    } else if (flag == "--readFilesIn") {
        readFilesIn.clear();
        while (arg.more())
            readFilesIn.emplace_back(arg.value());
        if (readFilesIn.empty() || readFilesIn.size() > 3)
            throw std::invalid_argument(
                "--readFilesIn requires one or two RNA FASTQ paths and an optional barcode FASTQ");
    } else if (flag == "--readFilesSAMattrKeep" || flag == "--soloInputSAMattrBarcodeSeq" ||
               flag == "--soloInputSAMattrBarcodeQual") {
        auto& tags = flag == "--readFilesSAMattrKeep"         ? attributes.input_tags
                     : flag == "--soloInputSAMattrBarcodeSeq" ? input.reads.alignment.sequence
                                                              : input.reads.alignment.quality;
        tags.clear();
        do {
            auto tag = arg.value();
            if (tag == "-" && flag != "--readFilesSAMattrKeep") break;
            if (tag.size() != 2 && !(flag == "--readFilesSAMattrKeep" && (tag == "All" || tag == "None")))
                throw std::invalid_argument("expected two-character SAM tags");
            tags.emplace_back(tag);
        } while (arg.more());
    } else if (flag.starts_with("--readFiles") || flag == "--sysShell" || flag == "--outQSconversionAdd") {
        input.parse(flag, arg.argc, arg.argv, arg.next);
    } else if (flag.starts_with("--clip")) {
        clip.parse(flag, arg.argc, arg.argv, arg.next);
    } else
        return false;
    return true;
}

bool AlignmentCommand::parseQuantification(Argument arg) {
    const auto flag = arg.flag;
    if (flag == "--readQualityScoreBase") {
        const auto text = arg.value();
        auto& base = quant.solo.quality_base;
        const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), base);
        if (error != std::errc{} || end != text.data() + text.size() || base > 255)
            throw std::invalid_argument("invalid --readQualityScoreBase");
    } else if (flag.starts_with("--solo") || flag == "--genomeChrSetMitochondrial") {
        parseSoloOption(quant.solo, flag, arg.argc, arg.argv, arg.next);
    } else if (flag == "--quantMode") {
        quant.gene_counts = quant.transcripts.enabled = false;
        do {
            const auto mode = arg.value();
            if (mode == "GeneCounts")
                quant.gene_counts = true;
            else if (mode == "TranscriptomeSAM")
                quant.transcripts.enabled = true;
            else if (mode != "-")
                throw std::invalid_argument("unsupported --quantMode");
        } while (arg.more());
    } else if (flag == "--quantTranscriptomeSAMoutput") {
        const auto mode = arg.value();
        auto& t = quant.transcripts;
        t.allow_indels = mode == "BanSingleEnd" || mode == "BanSingleEnd_ExtendSoftclip";
        t.allow_clips = mode == "BanSingleEnd";
        if (!t.allow_indels && mode != "BanSingleEnd_BanIndels_ExtendSoftclip")
            throw std::invalid_argument("invalid --quantTranscriptomeSAMoutput");
    } else if (flag == "--quantTranscriptomeBAMcompression") {
        const auto s = arg.value();
        auto& level = quant.transcripts.compression;
        auto [p, ec] = std::from_chars(s.begin(), s.end(), level);
        if (ec != std::errc{} || p != s.end() || level < -2 || level > 10)
            throw std::invalid_argument("invalid --quantTranscriptomeBAMcompression");
        if (level == 10) level = 9;
    } else
        return false;
    return true;
}

bool AlignmentCommand::parseReference(Argument arg) {
    const auto flag = arg.flag;
    auto& annotation = junctions.annotation;
    if (flag == "--genomeLoad")
        load = parseGenomeLoad(arg.value());
    else if (flag == "--genomeTransformOutput") {
        do {
            const auto mode = arg.value();
            if (mode == "SAM")
                original_sam = true;
            else if (mode == "Quant")
                original_quant = true;
            else if (mode == "SJ")
                original_sj = true;
            else if (mode == "None")
                break;
            else
                throw std::invalid_argument("invalid --genomeTransformOutput");
        } while (arg.more());
    } else if (flag == "--genomeType") {
        if (arg.value() != "Full") throw std::invalid_argument("alignReads requires --genomeType Full");
    } else if (flag == "--genomeDir")
        genomeDir = arg.value();
    else if (flag == "--twopassMode") {
        const auto mode = arg.value();
        if (mode != "None" && mode != "Basic") throw std::invalid_argument("invalid --twopassMode");
        junctions.two_pass = mode == "Basic";
    } else if (flag == "--genomeFastaFiles") {
        junctions.fasta.clear();
        do {
            const auto file = arg.value();
            if (file != "-") junctions.fasta.emplace_back(file);
        } while (arg.more());
    } else if (flag == "--sjdbFileChrStartEnd") {
        annotation.sjdbFileChrStartEnd.clear();
        do {
            const auto path = arg.value();
            if (path != "-") annotation.sjdbFileChrStartEnd.emplace_back(path);
        } while (arg.more());
    } else if (flag == "--sjdbGTFfile") {
        const auto path = arg.value();
        if (path == "-")
            annotation.sjdbGTFfile.reset();
        else
            annotation.sjdbGTFfile = path;
    } else if (flag == "--sjdbGTFchrPrefix") {
        const auto prefix = arg.value();
        annotation.sjdbGTFchrPrefix = prefix == "-" ? "" : prefix;
    } else if (flag == "--sjdbGTFfeatureExon")
        annotation.sjdbGTFfeatureExon = arg.value();
    else if (flag == "--sjdbGTFtagExonParentGene")
        annotation.sjdbGTFtagExonParentGene = arg.value();
    else if (flag == "--sjdbGTFtagExonParentTranscript")
        annotation.sjdbGTFtagExonParentTranscript = arg.value();
    else if (flag == "--sjdbGTFtagExonParentGeneName" || flag == "--sjdbGTFtagExonParentGeneType") {
        auto& tags = flag == "--sjdbGTFtagExonParentGeneName" ? annotation.sjdbGTFtagExonParentGeneName
                                                              : annotation.sjdbGTFtagExonParentGeneType;
        tags.clear();
        do {
            tags.emplace_back(arg.value());
        } while (arg.more());
    } else if (flag == "--sjdbInsertSave") {
        annotation.sjdbInsertSave = arg.value();
        if (annotation.sjdbInsertSave != "Basic" && annotation.sjdbInsertSave != "All")
            throw std::invalid_argument("invalid --sjdbInsertSave");
    } else if (flag == "--readMapNumber" || flag == "--twopass1readsN" || flag == "--sjdbOverhang" ||
               flag == "--limitSjdbInsertNsj") {
        const auto token = arg.value();
        if (token == "-1" && (flag == "--readMapNumber" || flag == "--twopass1readsN")) {
            (flag == "--readMapNumber" ? limit : junctions.pass1_limit).reset();
            return true;
        }
        std::uint64_t n = 0;
        auto [end, ec] = std::from_chars(token.data(), token.data() + token.size(), n);
        if (ec != std::errc{} || end != token.end() || !n)
            throw std::invalid_argument("invalid " + std::string(flag));
        if (flag == "--twopass1readsN")
            junctions.pass1_limit = n;
        else if (flag == "--sjdbOverhang") {
            if (n > 100000) throw std::invalid_argument("excessive --sjdbOverhang");
            annotation.sjdbOverhang = n;
        } else if (flag == "--limitSjdbInsertNsj")
            annotation.limitSjdbInsertNsj = n;
        else
            limit = n;
    } else
        return false;
    return true;
}

bool AlignmentCommand::parseOutput(Argument arg) {
    const auto flag = arg.flag;
    if (flag == "--outFileNamePrefix")
        outFileNamePrefix = arg.value();
    else if (flag == "--outStd") {

        const auto mode = arg.value();
        if (mode == "Log")
            output.stdout_mode = OutputOptions::Log;
        else if (mode == "SAM")
            output.stdout_mode = OutputOptions::Sam;
        else if (mode == "BAM_Unsorted")
            output.stdout_mode = OutputOptions::Unsorted;
        else if (mode == "BAM_SortedByCoordinate")
            output.stdout_mode = OutputOptions::Sorted;
        else if (mode == "BAM_Quant")
            output.stdout_mode = OutputOptions::Quant;
        else
            throw std::invalid_argument("invalid --outStd");
    } else if (flag == "--varVCFfile") {
        attributes.vcf = arg.value();
        if (attributes.vcf == "-") attributes.vcf.clear();
    } else if (flag == "--waspOutputMode") {
        const auto mode = arg.value();
        if (mode != "SAMtag" && mode != "None") throw std::invalid_argument("invalid --waspOutputMode");
        attributes.wasp = mode == "SAMtag";
    } else if (flag == "--outSAMtlen") {
        const auto mode = arg.value();
        output.outer_template = quant.transcripts.outer_template = mode == "2";
        if (!output.outer_template && mode != "1") throw std::invalid_argument("invalid --outSAMtlen");
    } else if (flag == "--outSAMfilter") {
        const auto filter = arg.value();
        using Filter = SamAttributes::ReferenceFilter;
        if (filter == "None")
            attributes.filter = Filter::None;
        else if (filter == "KeepAllAddedReferences")
            attributes.filter = Filter::Any;
        else if (filter == "KeepOnlyAddedReferences")
            attributes.filter = Filter::Only;
        else
            throw std::invalid_argument("invalid --outSAMfilter");
    } else if (flag == "--outSAMtype") {
        const auto type = arg.value();
        output.sam = type == "SAM";
        output.bam_unsorted = output.bam_sorted = false;
        if (type == "BAM") {
            while (arg.more()) {
                const auto order = arg.value();
                if (order == "Unsorted")
                    output.bam_unsorted = true;
                else if (order == "SortedByCoordinate")
                    output.bam_sorted = true;
                else
                    throw std::invalid_argument("unknown BAM ordering");
            }
            if (!output.bam_unsorted && !output.bam_sorted)
                throw std::invalid_argument("BAM requires an ordering");
        } else if (!output.sam && type != "None")
            throw std::invalid_argument("invalid --outSAMtype");
    } else if (flag == "--outTmpKeep") {
        const auto mode = arg.value();
        if (mode != "All" && mode != "None")
            throw std::invalid_argument("--outTmpKeep expects All or None");
        output.keep_temp = mode == "All";
    } else if (flag == "--outTmpDir") {
        const auto path = arg.value();
        if (path != "-") output.temp_dir = path;
    } else if (flag == "--outBAMsortingThreadN" || flag == "--outBAMsortingBinsN" ||
               flag == "--limitBAMsortRAM") {
        const auto token = arg.value();
        std::uint64_t n{};
        auto [end, ec] = std::from_chars(token.data(), token.data() + token.size(), n);
        if (ec != std::errc{} || end != token.end() || (flag == "--outBAMsortingThreadN" && n > 256) ||
            (flag == "--outBAMsortingBinsN" && (n == 0 || n > 65536)))
            throw std::invalid_argument("invalid " + std::string(flag));
        if (flag == "--outBAMsortingThreadN")
            output.sort_threads = n;
        else if (flag == "--outBAMsortingBinsN")
            output.bins = n;
        else
            output.sort_memory = n;
    } else if (flag == "--outBAMcompression") {
        const auto token = arg.value();
        auto [end, ec] = std::from_chars(token.data(), token.data() + token.size(), output.compression);
        if (ec != std::errc{} || end != token.end() || output.compression < -1 || output.compression > 9)
            throw std::invalid_argument("--outBAMcompression requires -1 to 9");
    } else if (flag == "--outSAMmode") {
        const auto mode = arg.value();
        output.no_quality = mode == "NoQS";
        disable_output = mode == "None";
        if (mode != "Full" && !disable_output && !output.no_quality)
            throw std::invalid_argument("invalid --outSAMmode");
    } else if (flag == "--outSAMunmapped") {
        const auto mode = arg.value();
        if (mode != "None" && mode != "Within")
            throw std::invalid_argument("--outSAMunmapped supports None or Within");
        within = mode == "Within";
    } else if (flag == "--outSAMorder") {
        outSAMorder = arg.value();
        if (outSAMorder != "Paired" && outSAMorder != "PairedKeepInputOrder")
            throw std::invalid_argument("invalid --outSAMorder");
    } else
        return false;
    return true;
}

void AlignmentCommand::prepareAlignment() {
    if (!bam_jobs.source.empty() || bam_jobs.duplicates.enabled)
        throw std::invalid_argument("BAM postprocessing requires --runMode inputAlignmentsFromBAM");
    if (bam_jobs.signal.format && (disable_output || !output.bam_sorted))
        throw std::invalid_argument("--outWigType requires --outSAMtype BAM SortedByCoordinate");
    // Promote the highest-scoring hits before applying the output
    // limit. Keep all hits available to counting and transcript projection.
    if (attributes.max_hits != UINT64_MAX) align.selection.outSAMmultNmax = UINT64_MAX;
    if (align.sj.novel && (!align.sj.enabled || outSAMorder == "PairedKeepInputOrder"))
        throw std::invalid_argument("BySJout requires --outSJtype Standard and --outSAMorder Paired");
    if (align.sj.novel && profile)
        throw std::invalid_argument("--profile-stages requires --outFilterType Normal");
    if (attributes.filter != SamAttributes::ReferenceFilter::None) {
        if (junctions.fasta.empty())
            throw std::invalid_argument("--outSAMfilter requires --genomeFastaFiles");
        attributes.custom = true;
    }
}

void AlignmentCommand::prepareInputs() {
    input.prepare(readFilesIn, attributes, junctions.two_pass);
    if (readFilesIn.empty()) throw std::invalid_argument("--readFilesIn is required");
    auto& source = input.reads.alignment;
    if (source.enabled) {
        if (readFilesIn.size() != 1) throw std::invalid_argument("provide a single SAM or BAM file list");
        if (source.binary && !input.reads.command.empty())
            throw std::invalid_argument("use SAM input for commands that convert BAM to SAM");
        if (quant.solo.enabled && (source.sequence.empty() || quant.solo.barcode_mate))
            throw std::invalid_argument("SAM barcodes require --soloInputSAMattrBarcodeSeq");
        if (quant.solo.string_labels && source.sequence.size() != 2)
            throw std::invalid_argument("String barcodes require two SAM tags for the cell label and UMI");
        if (source.paired) readFilesIn.push_back(readFilesIn.front());
        attributes.input_alignment = true;
        source.capture_tags = output.enabled() || attributes.fastx || quant.transcripts.write();
    }
    prepareSolo(quant.solo, readFilesIn, source.enabled);
    if (quant.solo.enabled && quant.solo.junctions && !align.sj.enabled)
        throw std::invalid_argument("--soloFeatures SJ requires --outSJtype Standard");
    input.reads.clipping = clip.build(readFilesIn.size());
    if (quant.solo.enabled && quant.solo.barcode_mate) {
        const auto m = quant.solo.barcode_mate - 1;
        const auto& clipping = input.reads.clipping;
        if (!clipping ||
            (!clipping->mates[m].ends[0].fixed_bases && !clipping->mates[m].ends[1].fixed_bases))
            throw std::invalid_argument("clip --soloBarcodeMate with --clip5pNbases or --clip3pNbases");
    }
    if (profile && readFilesIn.size() == 2)
        throw std::invalid_argument("--profile-stages currently supports single-end reads only");
    if (junctions.pass1_limit && !junctions.two_pass)
        throw std::invalid_argument("--twopass1readsN requires --twopassMode Basic");
}

void AlignmentCommand::prepareOutputs() {
    if (disable_output) output.sam = output.bam_sorted = output.bam_unsorted = false;
    align.original = original_sam || original_quant || original_sj;
    if (align.original) {
        if ((output.enabled() && !original_sam) || (quant.enabled() && !original_quant))
            throw std::invalid_argument(
                "--genomeTransformOutput requires one coordinate system for all active outputs");
        if (profile || align.chim.minimum || !attributes.vcf.empty() || align.sj.novel ||
            quant.solo.enabled || junctions.insert())
            throw std::invalid_argument("original coordinates require a fixed reference without Solo, "
                                        "chimeras, variants, BySJout or stage profiling");
    }
    if (output_buffer && output.enabled()) {
        // Reserve enough space for every fragment even if all of them
        // reach the user-specified single-read upper bound.
        if (!output.max_record) output.max_record = std::min<std::uint64_t>(100000, output_buffer);
        if (output.max_record > output_buffer)
            throw std::invalid_argument("output buffer smaller than --limitOutSAMoneReadBytes");
        input.reads.limits.max_fragments = output_buffer / output.max_record;
    }

    quant.transcripts.stdout_bam = output.stdout_mode == OutputOptions::Quant;
    if ((output.stdout_mode == OutputOptions::Sam && !output.sam) ||
        (output.stdout_mode == OutputOptions::Unsorted && !output.bam_unsorted) ||
        (output.stdout_mode == OutputOptions::Sorted && !output.bam_sorted) ||
        (quant.transcripts.stdout_bam && !quant.transcripts.write()))
        throw std::invalid_argument("--outStd requires the selected output to be enabled");
    if (output.stdout_mode == OutputOptions::Sorted && bam_jobs.signal.format)
        throw std::invalid_argument("signal generation needs a sorted BAM on disk");
    if (const auto& c = align.chim; c.minimum) {
        if (c.within && !output.bam_sorted && !output.bam_unsorted)
            throw std::invalid_argument("WithinBAM requires BAM output");
        if (c.separate && c.multiple)
            throw std::invalid_argument("SeparateSAMold requires --chimMultimapNmax 0");
    }
    if (!output.sam && outSAMorder == "PairedKeepInputOrder")
        throw std::invalid_argument("PairedKeepInputOrder requires SAM output");
}

// Transpose comma-separated mate lists into consecutive input groups.
// The first group supplies the legacy positional paths in the runtime API.
std::vector<FileGroup> fileGroups(const std::vector<std::string>& readFilesIn) {
    std::vector<FileGroup> groups;
    for (std::size_t mate = 0; mate < readFilesIn.size(); ++mate) {
        const auto& names = readFilesIn[mate];
        std::size_t start = 0, index = 0;
        for (;;) {
            const auto end = names.find(',', start);
            auto path = names.substr(start, end - start);
            if (path.empty()) throw std::invalid_argument("empty FASTQ path");
            if (!mate) groups.emplace_back();
            if (index == groups.size()) throw std::invalid_argument("unequal mate file lists");
            groups[index++][mate] = std::move(path);
            if (end == std::string::npos) break;
            start = end + 1;
        }
        if (index != groups.size()) throw std::invalid_argument("unequal mate file lists");
    }

    return groups;
}

void AlignmentCommand::prepareReadGroups(std::size_t group_count) {
    if (align.chim.minimum && align.chim.within &&
        std::find(attributes.tags.begin(), attributes.tags.end(), "NM") == attributes.tags.end()) {
        attributes.tags.push_back("NM");
        attributes.custom = true;
    }
    finishSamOptions(attributes, output, group_count, quant.solo);
    if (quant.solo.smart) {
        auto& names = quant.solo.group_names;
        names = attributes.group_ids;
        if (names.empty()) throw std::invalid_argument("SmartSeq requires a manifest or read group IDs");
        if (names.size() == 1) names.resize(group_count, names.front());
        if (names.size() != group_count)
            throw std::invalid_argument("SmartSeq expects one ID per file group");
    }
}

int AlignmentCommand::alignReads(std::vector<FileGroup> groups, std::string command) {
    const auto first = groups.front();
    groups.erase(groups.begin());
    const std::filesystem::path sam(outFileNamePrefix + "Aligned.out.sam");
    if (!sam.parent_path().empty()) createRunDirectories(sam.parent_path());

    // Both layouts use the same output and filtering policies. Only the
    // input paths, stage profiling and mate overlap depend on the layout.
    const auto configure = [&](auto& options) {
        options.genome_dir = genomeDir;
        options.output_sam = sam;
        options.command_line = std::move(command);
        options.threads = runThreadN;
        options.io_backend = backend;
        options.outFileNamePrefix = outFileNamePrefix;
        options.outSAMunmappedWithin = within;
        options.outSAMorder = outSAMorder;
        options.mapping_backends = mapping_backends;
        options.output = output;
        options.read_limit = limit;
        options.more_inputs = std::move(groups);
        options.junctions = junctions;
        options.quant = quant;
        options.attributes = attributes;
        options.reads = input.reads;
        options.align = align;
    };

    if (readFilesIn.size() == 1) {
        SingleSamOptions options;
        configure(options);
        options.reads_fastq = first[0];
        options.profile_stages = profile;
        return runAlignSingleSam(options, runtime_profile);
    }
    PairedSamOptions options;
    configure(options);
    options.mate1_fastq = first[0];
    options.mate2_fastq = first[1];
    options.overlap = overlap;
    return runAlignPairedSam(options, runtime_profile);
}

int AlignmentCommand::execute(int argc, char** argv) {
    if (bam_jobs.standalone) {
        bam_jobs.duplicates.limit = output.sort_memory;
        bam_jobs.duplicates.compression = output.compression;
        bam_jobs.process(outFileNamePrefix, runThreadN);
        return 0;
    }
    if (!explicit_backends) mapping_backends = MappingBackendOptions::singleEndDefaults(genomeDir);
    if (reference_bytes &&
        (std::filesystem::file_size(std::filesystem::path(genomeDir) / "reference.bin") !=
             reference_bytes ||
         std::filesystem::file_size(std::filesystem::path(genomeDir) / "index.sa") != index_bytes))
        throw std::invalid_argument("--genomeFileSizes differs from the Krinon reference and index");
    if (load == GenomeLoad::Remove || load == GenomeLoad::LoadAndExit) {
        manageGenomeCache(genomeDir, load == GenomeLoad::LoadAndExit, mapping_backends.seed == "krinon",
                          runThreadN, align.seeds.seedSearchLmax != 0);
        return 0;
    }
    prepareAlignment();
    prepareInputs();
    prepareOutputs();
    auto groups = fileGroups(readFilesIn);
    prepareReadGroups(groups.size());
    std::string command;
    for (int i = 0; i < argc; ++i) {
        if (i) command += ' ';
        command += argv[i];
    }
    const int result = alignReads(std::move(groups), std::move(command));
    if (!result && load == GenomeLoad::LoadAndRemove)
        manageGenomeCache(genomeDir, false, mapping_backends.seed == "krinon", runThreadN,
                          align.seeds.seedSearchLmax != 0);
    if (!result && bam_jobs.signal.format) {
        bam_jobs.source = outFileNamePrefix + "Aligned.sortedByCoord.out.bam";
        bam_jobs.process(outFileNamePrefix, runThreadN);
    }
    return result;
}
} // namespace

int runAlignReads(int argc, char** argv) {
    try {
        AlignmentCommand command;
        command.parse(argc, argv);
        return command.execute(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "alignReads: " << error.what() << '\n';
        return 2;
    }
}
