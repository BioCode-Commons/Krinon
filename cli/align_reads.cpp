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

#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

int runAlignReads(int argc, char** argv) {
    try {
        std::string genomeDir = "./GenomeDir/", outFileNamePrefix = "./";
        std::vector<std::string> readFilesIn;
        std::uint32_t runThreadN = 1;
        std::string backend = "pread", outSAMorder = "Paired";
        krinon::star2711b::MappingBackendOptions mapping_backends;
        krinon::star2711b::OverlapConfig overlap{};
        krinon::star2711b::OutputOptions output;
        std::optional<std::uint64_t> limit;
        std::uint64_t output_buffer=0;
        std::uint64_t reference_bytes=0,index_bytes=0;
        krinon::star2711b::JunctionOptions junctions;
        krinon::star2711b::QuantOptions quant;
        krinon::star2711b::SamAttributes attributes;
        krinon::star2711b::InputOptions input;
        krinon::star2711b::ClipOptions clip;
        krinon::star2711b::BamProcessing bam_jobs;
        krinon::star2711b::AlignConfig align;
        using krinon::star2711b::GenomeLoad;
        auto load=GenomeLoad::NoSharedMemory;
        auto& annotation=junctions.annotation;
        bool disable_output = false;
        bool original_sam=false,original_quant=false,original_sj=false;
        bool explicit_backends = false;
        bool within = false, profile = false, runtime_profile = false;
        for (int i = 1; i < argc;) {
            const std::string_view flag(argv[i++]);
            auto value = [&]() -> std::string_view {
                if (i == argc || std::string_view(argv[i]).starts_with("--"))
                    throw std::invalid_argument("missing value for " + std::string(flag));
                return argv[i++];
            };
            if (flag == "--runMode") {
                const auto mode=value();
                bam_jobs.standalone=mode=="inputAlignmentsFromBAM";
                if (!bam_jobs.standalone && mode!="alignReads") throw std::invalid_argument("unsupported --runMode");
            } else if (flag.starts_with("--outWig") || flag.starts_with("--bamRemoveDuplicates") ||
                       flag=="--inputBAMfile") {
                bam_jobs.parse(flag,argc,argv,i);
            } else if (flag=="--outStd") {
                using O=krinon::star2711b::OutputOptions;
                const auto mode=value();
                if (mode=="Log") output.stdout_mode=O::Log;
                else if (mode=="SAM") output.stdout_mode=O::Sam;
                else if (mode=="BAM_Unsorted") output.stdout_mode=O::Unsorted;
                else if (mode=="BAM_SortedByCoordinate") output.stdout_mode=O::Sorted;
                else if (mode=="BAM_Quant") output.stdout_mode=O::Quant;
                else throw std::invalid_argument("invalid --outStd");
            } else if (flag=="--readMatesLengthsIn") {
                const auto mode=value();
                if (mode!="Equal" && mode!="NotEqual") throw std::invalid_argument("invalid --readMatesLengthsIn");
                input.reads.limits.equal_mates=mode=="Equal";
            } else if (flag=="--limitIObufferSize" || flag=="--limitOutSAMoneReadBytes" ||
                       flag=="--genomeFileSizes") {
                const auto bytes=[&](bool allow_zero=false) {
                    std::uint64_t n=0;
                    const auto token=value();
                    const auto [end,ec]=std::from_chars(token.data(),token.data()+token.size(),n);
                    if (ec!=std::errc{} || end!=token.end() || (!n && !allow_zero))
                        throw std::invalid_argument("invalid byte count for "+std::string(flag));
                    return n;
                };
                if (flag=="--genomeFileSizes") {
                    reference_bytes=bytes(true);
                    index_bytes=reference_bytes ? bytes() : 0;
                } else if (flag=="--limitIObufferSize") {
                    input.reads.limits.input_bytes=bytes();
                    output_buffer=bytes();
                } else output.max_record=bytes();
            } else if (flag=="--readQualityScoreBase") {
                const auto text=value();
                auto& base=quant.solo.quality_base;
                const auto [end,error]=std::from_chars(text.data(),text.data()+text.size(),base);
                if (error!=std::errc{} || end!=text.data()+text.size() || base>255)
                    throw std::invalid_argument("invalid --readQualityScoreBase");
            } else if (flag=="--varVCFfile") {
                attributes.vcf=value();
                if (attributes.vcf=="-") attributes.vcf.clear();
            } else if (flag=="--waspOutputMode") {
                const auto mode=value();
                if (mode!="SAMtag" && mode!="None") throw std::invalid_argument("invalid --waspOutputMode");
                attributes.wasp=mode=="SAMtag";
            } else if (flag=="--outSAMtlen") {
                const auto mode=value();
                output.outer_template=quant.transcripts.outer_template=mode=="2";
                if (!output.outer_template && mode!="1") throw std::invalid_argument("invalid --outSAMtlen");
            } else if (flag=="--runRNGseed") {
                const auto token=value();
                std::int32_t seed=0;
                const auto [p,e]=std::from_chars(token.data(),token.data()+token.size(),seed);
                if (e!=std::errc{} || p!=token.end()) throw std::invalid_argument("invalid --runRNGseed");
                align.random_seed=quant.transcripts.random_seed=std::uint32_t(seed);
            } else if (flag=="--genomeLoad") load=krinon::star2711b::parseGenomeLoad(value());
            else if (flag=="--genomeTransformOutput") {
                do {
                    const auto mode=value();
                    if (mode=="SAM") original_sam=true;
                    else if (mode=="Quant") original_quant=true;
                    else if (mode=="SJ") original_sj=true;
                    else if (mode=="None") break;
                    else throw std::invalid_argument("invalid --genomeTransformOutput");
                } while (i<argc && !std::string_view(argv[i]).starts_with("--"));
            } else if (flag=="--genomeType") {
                if (value()!="Full") throw std::invalid_argument("alignReads requires --genomeType Full");
            } else if (flag == "--genomeDir") genomeDir = value();
            else if (flag == "--readFilesIn") {
                readFilesIn.clear();
                while (i < argc && !std::string_view(argv[i]).starts_with("--"))
                    readFilesIn.emplace_back(argv[i++]);
                if (readFilesIn.empty() || readFilesIn.size() > 3)
                    throw std::invalid_argument("--readFilesIn requires one or two RNA FASTQ paths and an optional barcode FASTQ");
            } else if (flag=="--readFilesSAMattrKeep" || flag=="--soloInputSAMattrBarcodeSeq" ||
                       flag=="--soloInputSAMattrBarcodeQual") {
                auto& tags=flag=="--readFilesSAMattrKeep" ? attributes.input_tags :
                    flag=="--soloInputSAMattrBarcodeSeq" ? input.reads.alignment.sequence :
                    input.reads.alignment.quality;
                tags.clear();
                do {
                    auto tag=value();
                    if (tag=="-" && flag!="--readFilesSAMattrKeep") break;
                    if (tag.size()!=2 && !(flag=="--readFilesSAMattrKeep" && (tag=="All" || tag=="None")))
                        throw std::invalid_argument("expected two-character SAM tags");
                    tags.emplace_back(tag);
                } while (i<argc && !std::string_view(argv[i]).starts_with("--"));
            } else if (flag.starts_with("--readFiles") || flag=="--sysShell" || flag=="--outQSconversionAdd") {
                input.parse(flag,argc,argv,i);
            } else if (flag.starts_with("--clip")) {
                clip.parse(flag,argc,argv,i);
            } else if (flag.starts_with("--solo") || flag=="--genomeChrSetMitochondrial") {
                krinon::star2711b::parseSoloOption(quant.solo,flag,argc,argv,i);
            } else if (flag == "--quantMode") {
                quant.gene_counts = quant.transcripts.enabled = false;
                do {
                    const auto mode=value();
                    if (mode=="GeneCounts") quant.gene_counts=true;
                    else if (mode=="TranscriptomeSAM") quant.transcripts.enabled=true;
                    else if (mode!="-") throw std::invalid_argument("unsupported --quantMode");
                } while (i<argc && !std::string_view(argv[i]).starts_with("--"));
            } else if (flag == "--quantTranscriptomeSAMoutput") {
                const auto mode=value();
                auto& t=quant.transcripts;
                t.allow_indels=mode=="BanSingleEnd" || mode=="BanSingleEnd_ExtendSoftclip";
                t.allow_clips=mode=="BanSingleEnd";
                if (!t.allow_indels && mode!="BanSingleEnd_BanIndels_ExtendSoftclip")
                    throw std::invalid_argument("invalid --quantTranscriptomeSAMoutput");
            } else if (flag == "--quantTranscriptomeBAMcompression") {
                const auto s=value();
                auto& level=quant.transcripts.compression;
                auto [p,ec]=std::from_chars(s.begin(),s.end(),level);
                if (ec!=std::errc{} || p!=s.end() || level<-2 || level>10)
                    throw std::invalid_argument("invalid --quantTranscriptomeBAMcompression");
                if (level==10) level=9;
            } else if (flag == "--twopassMode") {
                const auto mode=value();
                if (mode!="None" && mode!="Basic") throw std::invalid_argument("invalid --twopassMode");
                junctions.two_pass=mode=="Basic";
            } else if (flag=="--genomeFastaFiles") {
                junctions.fasta.clear();
                do {
                    const auto file=value();
                    if (file!="-") junctions.fasta.emplace_back(file);
                } while (i<argc && !std::string_view(argv[i]).starts_with("--"));
            } else if (flag=="--outSAMfilter") {
                const auto filter=value();
                using Filter=krinon::star2711b::SamAttributes::ReferenceFilter;
                if (filter=="None") attributes.filter=Filter::None;
                else if (filter=="KeepAllAddedReferences") attributes.filter=Filter::Any;
                else if (filter=="KeepOnlyAddedReferences") attributes.filter=Filter::Only;
                else throw std::invalid_argument("invalid --outSAMfilter");
            } else if (flag == "--sjdbFileChrStartEnd") {
                annotation.sjdbFileChrStartEnd.clear();
                do {
                    const auto path=value();
                    if (path!="-") annotation.sjdbFileChrStartEnd.emplace_back(path);
                } while (i<argc && !std::string_view(argv[i]).starts_with("--"));
            } else if (flag == "--sjdbGTFfile") {
                const auto path=value();
                if (path=="-") annotation.sjdbGTFfile.reset();
                else annotation.sjdbGTFfile=path;
            } else if (flag == "--sjdbGTFchrPrefix") {
                const auto prefix=value();
                annotation.sjdbGTFchrPrefix=prefix=="-" ? "" : prefix;
            } else if (flag == "--sjdbGTFfeatureExon") annotation.sjdbGTFfeatureExon=value();
            else if (flag == "--sjdbGTFtagExonParentGene") annotation.sjdbGTFtagExonParentGene=value();
            else if (flag == "--sjdbGTFtagExonParentTranscript") annotation.sjdbGTFtagExonParentTranscript=value();
            else if (flag == "--sjdbGTFtagExonParentGeneName" || flag == "--sjdbGTFtagExonParentGeneType") {
                auto& tags=flag=="--sjdbGTFtagExonParentGeneName" ?
                    annotation.sjdbGTFtagExonParentGeneName : annotation.sjdbGTFtagExonParentGeneType;
                tags.clear();
                do { tags.emplace_back(value()); } while (i<argc && !std::string_view(argv[i]).starts_with("--"));
            } else if (flag == "--sjdbInsertSave") {
                annotation.sjdbInsertSave=value();
                if (annotation.sjdbInsertSave!="Basic" && annotation.sjdbInsertSave!="All")
                    throw std::invalid_argument("invalid --sjdbInsertSave");
            } else if (flag == "--readMapNumber" || flag == "--twopass1readsN" ||
                       flag == "--sjdbOverhang" || flag == "--limitSjdbInsertNsj") {
                const auto token = value();
                if (token == "-1" && (flag == "--readMapNumber" || flag == "--twopass1readsN")) {
                    (flag=="--readMapNumber" ? limit : junctions.pass1_limit).reset();
                    continue;
                }
                std::uint64_t n = 0;
                auto [end, ec] = std::from_chars(token.data(), token.data() + token.size(), n);
                if (ec != std::errc{} || end != token.end() || !n)
                    throw std::invalid_argument("invalid " + std::string(flag));
                if (flag=="--twopass1readsN") junctions.pass1_limit=n;
                else if (flag=="--sjdbOverhang") {
                    if (n>100000) throw std::invalid_argument("excessive --sjdbOverhang");
                    annotation.sjdbOverhang=n;
                }
                else if (flag=="--limitSjdbInsertNsj") annotation.limitSjdbInsertNsj=n;
                else limit=n;
            } else if (flag == "--outFileNamePrefix") outFileNamePrefix = value();
            else if (flag == "--runThreadN" || flag == "--threads") {
                const auto token = value();
                const auto parsed = std::from_chars(token.data(), token.data()+token.size(), runThreadN);
                if (parsed.ec != std::errc{} || parsed.ptr != token.data()+token.size() ||
                    runThreadN == 0 || runThreadN > 256)
                    throw std::invalid_argument("--runThreadN must be between 1 and 256");
            } else if (flag == "--outSAMtype") {
                const auto type = value();
                output.sam = type == "SAM";
                output.bam_unsorted = output.bam_sorted = false;
                if (type == "BAM") {
                    while (i < argc && !std::string_view(argv[i]).starts_with("--")) {
                        const auto order = value();
                        if (order == "Unsorted") output.bam_unsorted = true;
                        else if (order == "SortedByCoordinate") output.bam_sorted = true;
                        else throw std::invalid_argument("unknown BAM ordering");
                    }
                    if (!output.bam_unsorted && !output.bam_sorted)
                        throw std::invalid_argument("BAM requires an ordering");
                } else if (!output.sam && type != "None")
                    throw std::invalid_argument("invalid --outSAMtype");
            } else if (flag=="--outTmpKeep") {
                const auto mode=value();
                if (mode!="All" && mode!="None") throw std::invalid_argument("--outTmpKeep expects All or None");
                output.keep_temp=mode=="All";
            } else if (flag == "--outTmpDir") {
                const auto path = value();
                if (path != "-") output.temp_dir = path;
            } else if (flag == "--outBAMsortingThreadN" || flag == "--outBAMsortingBinsN" ||
                       flag == "--limitBAMsortRAM") {
                const auto token = value();
                std::uint64_t n{};
                auto [end, ec] = std::from_chars(token.data(), token.data()+token.size(), n);
                if (ec != std::errc{} || end != token.end() ||
                    (flag == "--outBAMsortingThreadN" && n > 256) ||
                    (flag == "--outBAMsortingBinsN" && (n == 0 || n > 65536)))
                    throw std::invalid_argument("invalid " + std::string(flag));
                if (flag == "--outBAMsortingThreadN") output.sort_threads = n;
                else if (flag == "--outBAMsortingBinsN") output.bins = n;
                else output.sort_memory = n;
            } else if (flag == "--outBAMcompression") {
                const auto token = value();
                auto [end, ec] = std::from_chars(token.data(), token.data()+token.size(), output.compression);
                if (ec != std::errc{} || end != token.end() || output.compression < -1 || output.compression > 9)
                    throw std::invalid_argument("--outBAMcompression requires -1 to 9");
            } else if (flag == "--outSAMmode") {
                const auto mode = value();
                output.no_quality = mode == "NoQS";
                disable_output = mode == "None";
                if (mode != "Full" && !disable_output && !output.no_quality)
                    throw std::invalid_argument("invalid --outSAMmode");
            } else if (flag == "--outSAMunmapped") {
                const auto mode = value();
                if (mode != "None" && mode != "Within")
                    throw std::invalid_argument("--outSAMunmapped supports None or Within");
                within = mode == "Within";
            } else if (flag == "--outSAMorder") {
                outSAMorder = value();
                if (outSAMorder != "Paired" && outSAMorder != "PairedKeepInputOrder")
                    throw std::invalid_argument("invalid --outSAMorder");
            } else if (flag == "--peOverlapNbasesMin" || flag == "--peOverlapMMp") {
                if (!parseOverlapOption(flag, value(), overlap))
                    throw std::invalid_argument("invalid value for " + std::string(flag));
            } else if (flag == "--seed-backend" || flag == "--window-backend" || flag == "--stitch-backend") {
                const auto selected = value();
                if (selected != "star" && selected != "krinon")
                    throw std::invalid_argument("backend must be star or krinon");
                explicit_backends = true;
                auto& destination = flag == "--seed-backend" ? mapping_backends.seed :
                    flag == "--window-backend" ? mapping_backends.window : mapping_backends.stitch;
                destination = selected;
            } else if (flag == "--io-backend") {
                backend = value();
                if (backend != "pread" && backend != "mmap" && backend != "buffered")
                    throw std::invalid_argument("--io-backend supports pread (mmap and buffered are compatibility aliases)");
            } else if (flag == "--profile-stages") profile = true;
            else if (flag == "--profile-runtime") runtime_profile = true;
            else if (krinon::star2711b::parseAlignOption(align,flag,argc,argv,i)) continue;
            else if (flag.starts_with("--outSAM") || flag=="--outReadsUnmapped" || flag=="--readNameSeparator")
                krinon::star2711b::parseSamOption(attributes,flag,argc,argv,i);
            else throw std::invalid_argument("unsupported alignment option: " + std::string(flag));
        }
        if (bam_jobs.standalone) {
            bam_jobs.duplicates.limit=output.sort_memory;
            bam_jobs.duplicates.compression=output.compression;
            bam_jobs.process(outFileNamePrefix,runThreadN);
            return 0;
        }
        if (!explicit_backends)
            mapping_backends=krinon::star2711b::MappingBackendOptions::singleEndDefaults(genomeDir);
        if (reference_bytes &&
            (std::filesystem::file_size(std::filesystem::path(genomeDir)/"reference.bin")!=reference_bytes ||
             std::filesystem::file_size(std::filesystem::path(genomeDir)/"index.sa")!=index_bytes))
            throw std::invalid_argument("--genomeFileSizes differs from the Krinon reference and index");
        if (load==GenomeLoad::Remove || load==GenomeLoad::LoadAndExit) {
            krinon::star2711b::manageGenomeCache(genomeDir,load==GenomeLoad::LoadAndExit,
                                                mapping_backends.seed=="krinon",runThreadN,
                                                align.seeds.seedSearchLmax!=0);
            return 0;
        }
        align.share_index=load!=GenomeLoad::NoSharedMemory;
        if (!bam_jobs.source.empty() || bam_jobs.duplicates.enabled)
            throw std::invalid_argument("BAM postprocessing requires --runMode inputAlignmentsFromBAM");
        if (bam_jobs.signal.format && (disable_output || !output.bam_sorted))
            throw std::invalid_argument("--outWigType requires --outSAMtype BAM SortedByCoordinate");
        // Promote the highest-scoring hits before applying the output
        // limit. Keep all hits available to counting and transcript projection.
        if (attributes.max_hits!=UINT64_MAX) align.selection.outSAMmultNmax=UINT64_MAX;
        if (align.sj.novel && (!align.sj.enabled || outSAMorder=="PairedKeepInputOrder"))
            throw std::invalid_argument("BySJout requires --outSJtype Standard and --outSAMorder Paired");
        if (align.sj.novel && profile)
            throw std::invalid_argument("--profile-stages requires --outFilterType Normal");
        if (attributes.filter!=krinon::star2711b::SamAttributes::ReferenceFilter::None) {
            if (junctions.fasta.empty()) throw std::invalid_argument("--outSAMfilter requires --genomeFastaFiles");
            attributes.custom=true;
        }
        input.prepare(readFilesIn,attributes,junctions.two_pass);
        if (readFilesIn.empty()) throw std::invalid_argument("--readFilesIn is required");
        auto& source=input.reads.alignment;
        if (source.enabled) {
            if (readFilesIn.size()!=1) throw std::invalid_argument("provide a single SAM or BAM file list");
            if (source.binary && !input.reads.command.empty())
                throw std::invalid_argument("use SAM input for commands that convert BAM to SAM");
            if (quant.solo.enabled && (source.sequence.empty() || quant.solo.barcode_mate))
                throw std::invalid_argument("SAM barcodes require --soloInputSAMattrBarcodeSeq");
            if (quant.solo.string_labels && source.sequence.size()!=2)
                throw std::invalid_argument("String barcodes require two SAM tags for the cell label and UMI");
            if (source.paired) readFilesIn.push_back(readFilesIn.front());
            attributes.input_alignment=true;
            source.capture_tags=output.enabled() || attributes.fastx || quant.transcripts.write();
        }
        krinon::star2711b::prepareSolo(quant.solo,readFilesIn,source.enabled);
        if (quant.solo.enabled && quant.solo.junctions && !align.sj.enabled)
            throw std::invalid_argument("--soloFeatures SJ requires --outSJtype Standard");
        input.reads.clipping=clip.build(readFilesIn.size());
        if (quant.solo.enabled && quant.solo.barcode_mate) {
            const auto m=quant.solo.barcode_mate-1;
            const auto& clipping=input.reads.clipping;
            if (!clipping || (!clipping->mates[m].ends[0].fixed_bases &&
                              !clipping->mates[m].ends[1].fixed_bases))
                throw std::invalid_argument("clip --soloBarcodeMate with --clip5pNbases or --clip3pNbases");
        }
        if (profile && readFilesIn.size() == 2)
            throw std::invalid_argument("--profile-stages currently supports single-end reads only");
        if (junctions.pass1_limit && !junctions.two_pass)
            throw std::invalid_argument("--twopass1readsN requires --twopassMode Basic");
        if (disable_output) output.sam = output.bam_sorted = output.bam_unsorted = false;
        align.original=original_sam || original_quant || original_sj;
        if (align.original) {
            if ((output.enabled() && !original_sam) || (quant.enabled() && !original_quant))
                throw std::invalid_argument("--genomeTransformOutput requires one coordinate system for all active outputs");
            if (profile || align.chim.minimum || !attributes.vcf.empty() || align.sj.novel ||
                quant.solo.enabled || junctions.insert())
                throw std::invalid_argument("original coordinates require a fixed reference without Solo, chimeras, variants, BySJout or stage profiling");
        }
        if (output_buffer && output.enabled()) {
            // Reserve enough space for every fragment even if all of them
            // reach the user-specified single-read upper bound.
            if (!output.max_record) output.max_record=std::min<std::uint64_t>(100000,output_buffer);
            if (output.max_record>output_buffer)
                throw std::invalid_argument("output buffer smaller than --limitOutSAMoneReadBytes");
            input.reads.limits.max_fragments=output_buffer/output.max_record;
        }
        using O=krinon::star2711b::OutputOptions;
        quant.transcripts.stdout_bam=output.stdout_mode==O::Quant;
        if ((output.stdout_mode==O::Sam && !output.sam) ||
            (output.stdout_mode==O::Unsorted && !output.bam_unsorted) ||
            (output.stdout_mode==O::Sorted && !output.bam_sorted) ||
            (quant.transcripts.stdout_bam && !quant.transcripts.write()))
            throw std::invalid_argument("--outStd requires the selected output to be enabled");
        if (output.stdout_mode==O::Sorted && bam_jobs.signal.format)
            throw std::invalid_argument("signal generation needs a sorted BAM on disk");
        if (const auto& c=align.chim;c.minimum) {
            if (c.within && !output.bam_sorted && !output.bam_unsorted)
                throw std::invalid_argument("WithinBAM requires BAM output");
            if (c.separate && c.multiple)
                throw std::invalid_argument("SeparateSAMold requires --chimMultimapNmax 0");
        }
        if (!output.sam && outSAMorder == "PairedKeepInputOrder")
            throw std::invalid_argument("PairedKeepInputOrder requires SAM output");
        std::vector<std::array<std::filesystem::path, 2>> groups;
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
        if (align.chim.minimum && align.chim.within &&
            std::find(attributes.tags.begin(),attributes.tags.end(),"NM")==attributes.tags.end()) {
            attributes.tags.push_back("NM");
            attributes.custom=true;
        }
        krinon::star2711b::finishSamOptions(attributes,output,groups.size(),quant.solo);
        if (quant.solo.smart) {
            auto& names=quant.solo.group_names;
            names=attributes.group_ids;
            if (names.empty()) throw std::invalid_argument("SmartSeq requires a manifest or read group IDs");
            if (names.size()==1) names.resize(groups.size(),names.front());
            if (names.size()!=groups.size()) throw std::invalid_argument("SmartSeq expects one ID per file group");
        }
        const auto first = groups.front();
        groups.erase(groups.begin());
        std::string command;
        for (int i = 0; i < argc; ++i) {
            if (i) command += ' ';
            command += argv[i];
        }
        const std::filesystem::path sam(outFileNamePrefix + "Aligned.out.sam");
        if (!sam.parent_path().empty()) krinon::star2711b::createRunDirectories(sam.parent_path());
        using namespace krinon::star2711b;
        int result;
        if (readFilesIn.size() == 1) {
            result=runAlignSingleSam(SingleSamOptions{genomeDir, first[0], sam,
                std::move(command), profile, runThreadN, backend, outFileNamePrefix, within,
                outSAMorder, mapping_backends, output, limit, std::move(groups), junctions, quant, attributes, input.reads, align}, runtime_profile);
        } else result=runAlignPairedSam(PairedSamOptions{genomeDir, first[0], first[1],
            sam, std::move(command), runThreadN, backend, outFileNamePrefix, within,
            outSAMorder, mapping_backends, overlap, output, limit, std::move(groups), junctions, quant, attributes, input.reads, align}, runtime_profile);
        if (!result && load==GenomeLoad::LoadAndRemove)
            manageGenomeCache(genomeDir,false,mapping_backends.seed=="krinon",runThreadN,
                              align.seeds.seedSearchLmax!=0);
        if (!result && bam_jobs.signal.format) {
            bam_jobs.source=outFileNamePrefix+"Aligned.sortedByCoord.out.bam";
            bam_jobs.process(outFileNamePrefix,runThreadN);
        }
        return result;
    } catch (const std::exception& error) {
        std::cerr << "alignReads: " << error.what() << '\n';
        return 2;
    }
}
