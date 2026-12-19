#include "genome_generate.hpp"
#include "align_single.hpp"
#include "align_paired.hpp"
#include "align_reads.hpp"
#include "solo.hpp"
#include "parameters.hpp"
#include "lift_over.hpp"
#include <iostream>
#include <string_view>

static int dispatch(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << "KrinonRefactored\n"
                     "Usage: krinon-refactored --runMode genomeGenerate --genomeFastaFiles FILE... --genomeDir DIR [--sjdbGTFfile FILE --sjdbOverhang N] [--genomeChrBinNbits N] [--genomeSAindexNbases N] [--runThreadN N] [--profileGenomeGenerate]\n"
                     "Index options include --genomeSuffixLengthMax N, --limitGenomeGenerateRAM BYTES and --genomeType Full|Transcriptome.\n"
                     "Use --genomeTransformType Haploid|Diploid with --genomeTransformVCF FILE for transformed coordinates.\n"
                     "Restore original coordinates with --genomeTransformOutput SAM SJ Quant. All outputs share one reference.\n"
                     "Share index file pages with --genomeLoad LoadAndKeep|LoadAndRemove or prefetch/release with LoadAndExit|Remove.\n"
                     "Add references with --genomeFastaFiles FILE... [--outSAMfilter KeepAllAddedReferences|KeepOnlyAddedReferences].\n"
                     "Set worker payload limits with --limitIObufferSize IN OUT and --limitOutSAMoneReadBytes N.\n"
                     "Convert annotation coordinates with --runMode liftOver --genomeChainFiles FILE --sjdbGTFfile FILE\n"
                     "Load settings with --parametersFiles FILE... and override them on the command line.\n"
                     "Upgrade an existing index without rebuilding SA: upgradeIndex SOURCE_DIR NEW_DIR.\n"
                     "Also accepts: genomeGenerate, build-index.\n"
                     "Align reads: [--runMode alignReads] --genomeDir DIR --readFilesIn MATE1.fastq [MATE2.fastq] --runThreadN N --outFileNamePrefix PREFIX\n"
                     "Output: --outSAMtype SAM|None|BAM [Unsorted] [SortedByCoordinate]; --outBAMcompression -1..9; --outSAMmode Full|NoQS|None; --outSAMunmapped None|Within; --outSAMorder Paired|PairedKeepInputOrder.\n"
                     "Redirect alignments with --outStd SAM|BAM_Unsorted|BAM_SortedByCoordinate|BAM_Quant\n"
                     "Tags: --outSAMattributes Standard|None|All|TAG... --outSAMattrRGline ID:NAME [SM:SAMPLE] --outSAMstrandField intronMotif --outReadsUnmapped Fastx.\n"
                     "BAM processing with --runMode inputAlignmentsFromBAM --inputBAMfile FILE\n"
                     "  --outWigType bedGraph|wiggle [read1_5p|read2] or --bamRemoveDuplicatesType UniqueIdentical|UniqueIdenticalNotMulti\n"
                     "  --outWigNorm RPM|None --outWigStrand Stranded|Unstranded --outWigReferencesPrefix PREFIX\n"
                     "Read clipping with --clip5pNbases, --clip3pNbases, --clip3pAdapterSeq and --clipAdapterType Hamming|CellRanger4\n"
                     "With SAM/BAM input, --soloCBtype String --soloCBwhitelist None --soloInputSAMattrBarcodeSeq CB UB accepts cell names.\n"
                     "Group cells with --soloFeatures Gene Transcript3p --soloClusterCBfile FILE (barcode and numeric cluster).\n"
                     "Use --soloBarcodeMate 1|2 with fixed clipping for barcodes within an RNA mate.\n"
                     "Cell filtering: --runMode soloCellFiltering RAW_DIR OUTPUT_PREFIX --soloCellFilter TopCells N|CellRanger2.2|EmptyDrops_CR.\n"
                     "Quantification: --quantMode GeneCounts TranscriptomeSAM, --soloType SmartSeq, CB_UMI_Complex or CB_UMI_Simple --soloCBwhitelist FILE [--soloFeatures Gene GeneFull GeneFull_ExonOverIntron GeneFull_Ex50pAS SJ Velocyto].\n"
                     "Splice junctions: --twopassMode Basic [--twopass1readsN N], --sjdbFileChrStartEnd FILE..., --sjdbGTFfile GTF, --sjdbOverhang N.\n"
                     "Detect chimeras with --chimSegmentMin N --chimMultimapNmax N --chimOutType Junctions|SeparateSAMold|WithinBAM [SoftClip|HardClip]\n"
                     "Use --varVCFfile FILE with vA and vG tags and --waspOutputMode SAMtag for vW.\n"
                     "Sort: --outBAMsortingThreadN N --outBAMsortingBinsN N --limitBAMsortRAM BYTES --outTmpDir DIR.\n"
                     "For consecutive name-paired alignments use --readFilesType SAM PE or BAM PE, with SE for single reads.\n"
                     "Input: comma-separated FASTQ lists and --readMapNumber N (default -1, all fragments).\n"
                     "Krinon options: --io-backend pread (mmap|buffered are aliases), --profile-stages (single-end), --profile-runtime.\n"
                     "Mapping backends: --seed-backend star|krinon --window-backend star|krinon --stitch-backend star|krinon.\n"
                     "Paired-end overlap: --peOverlapNbasesMin N (default 0 disables merging), --peOverlapMMp RATIO (default 0.01).\n"
                     "Mapping defaults to krinon when krinon-search.ext exists. Otherwise defaults to star.\n"
                     "Unspecified stages in explicit backend selections default to star.\n"
                     "Legacy aliases: alignSingleSam/alignPairedSam with positional paths, --threads.\n"
                     "The generated reference.bin and index.sa use Krinon reference v1 / packed SA index v4 formats.\n";
        return 0;
    }
    if (argc>=2 && std::string_view(argv[1])=="upgradeIndex")
        return runUpgradeIndex(argc,argv);
    if (argc == 2 && std::string_view(argv[1]) == "--version") {
        std::cout << "krinon-refactored 0.2\n";
        return 0;
    }
    if (argc >= 2 && (std::string_view(argv[1]) == "genomeGenerate" ||
                      std::string_view(argv[1]) == "build-index"))
        return runGenomeGenerate(argc, argv, 2);
    if (argc >= 2 && std::string_view(argv[1]) == "alignSingleSam")
        return runAlignSingleSam(argc, argv);
    if (argc >= 2 && std::string_view(argv[1]) == "alignPairedSam")
        return runAlignPairedSam(argc, argv);
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string_view(argv[i])=="--runMode" && std::string_view(argv[i+1])=="liftOver")
            return krinon::star2711b::runLiftOver(argc,argv);
        if (std::string_view(argv[i])=="--runMode" && std::string_view(argv[i+1])=="soloCellFiltering")
            return krinon::star2711b::runSoloFiltering(argc,argv);
        if (std::string_view(argv[i]) == "--runMode" &&
            std::string_view(argv[i+1]) == "genomeGenerate")
            return runGenomeGenerate(argc, argv, 1);
    }
    if (argc >= 2 && std::string_view(argv[1]).starts_with("--"))
        return runAlignReads(argc, argv);
    std::cerr << "KrinonRefactored: unsupported command; see --help.\n";
    return 2;
}

int main(int argc,char** argv) {
    try {
        if (argc<2 || !std::string_view(argv[1]).starts_with("--")) return dispatch(argc,argv);
        krinon::star2711b::Parameters parameters(argc,argv);
        return dispatch(parameters.count(),parameters.data());
    } catch (const std::exception& error) {
        std::cerr<<"KrinonRefactored: "<<error.what()<<'\n';
        return 2;
    }
}
