"""GeneCounts counts reads. Barcode counting groups the same alignments by molecule."""
from pathlib import Path
import gzip
import random
import struct
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)

    def run(*args, ok=True):
        # This fixture builds a base index and exercises the STAR-compatible stages.
        if "--runMode" not in args:
            args = (*args, "--seed-backend", "star", "--window-backend", "star", "--stitch-backend", "star")
        p = subprocess.run([exe, *map(str, args)], cwd=root, capture_output=True, timeout=60)
        assert (p.returncode == 0) == ok, (args, p.stderr)

    genome = "".join(random.Random(81).choices("ACGT", k=18000))
    (root / "genome.fa").write_text(">chr1\n" + genome + "\n")
    (root / "genes.gtf").write_text("".join(
        f'chr1\ttest\texon\t{start}\t{end}\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
        for start, end in [(1001, 2000), (9001, 10000)]))
    run("--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", 5, "--genomeChrBinNbits", 10,
        "--sjdbGTFfile", "genes.gtf", "--sjdbOverhang", 99)

    def write(name, reads):
        (root / name).write_text("".join(
            f"@r{i}\n{s}\n+\n{'I'*len(s)}\n" for i, s in enumerate(reads)))

    # The exact TCAG match follows a one-base error. The intronic hit contributes to GeneFull
    # alone. Reads with N or homopolymer UMIs contribute to GeneCounts even when molecule counting
    # filters their UMIs.
    cb = ["ACGTAGTC", "ACGTAGTC", "ACGTAGTA", "ACGTTGCA", "TCATTGCA",
          "TCAGATCG", "ACGTAAAA", "ACGTNCGA", "ACGTACTG"]
    write("barcode.fq", cb)
    write("reads.fq", [genome[1300:1400]] * 8 + [genome[4000:4100]])
    (root / "whitelist").write_text("TCAG\nACGT\nCTAA\n")
    args = ["--readFilesIn", "reads.fq", "barcode.fq", "--runThreadN", 3,
            "--soloType", "CB_UMI_Simple", "--soloCBwhitelist", "whitelist",
            "--soloCBlen", 4, "--soloUMIstart", 5, "--soloUMIlen", 4,
            "--soloFeatures", "Gene", "GeneFull", "--soloCellFilter", "TopCells", 0,
            "--quantMode", "GeneCounts", "--outSAMtype", "None"]
    def matrix(name):
        return (root / "Solo.out" / name / "matrix.mtx").read_text().splitlines()[2:]

    run(*args, "--soloUMIdedup", "Exact")
    counts = (root / "ReadsPerGene.out.tab").read_text().splitlines()
    assert counts[-1].split() == ["g", "8", "8", "0"], counts
    assert matrix("Gene/raw") == ["1 3 2", "1 1 3", "1 3 2"]
    assert matrix("Gene/filtered") == ["1 1 1", "1 1 3"]
    assert matrix("GeneFull/raw") == ["1 3 2", "1 1 4", "1 3 2"]
    assert not (root / "Aligned.out.sam").exists()
    # Two barcode clusters and one duplicated UMI near the transcript end.
    (root/"clusters").write_text("ACGT 2\nTCAG 5\n")
    write("ends.fq",[genome[9450:9550]]*len(cb))
    end_args=[("ends.fq" if x=="reads.fq" else "Transcript3p" if x=="GeneFull" else x) for x in args]
    run(*end_args,"--soloClusterCBfile","clusters")
    assert matrix("Transcript3p")==["1 5 2","1 2 4","1 5 2"]
    td=root/"Solo.out/Transcript3p"
    assert (td/"features.tsv").read_text()=="t\t2000\tg\n"
    curve=list(map(float,(td/"transcriptEndDistanceDistribution.txt").read_text().splitlines()))
    assert len(curve)==1000 and abs(sum(curve)-1)<1e-5 and curve[450]>0 and curve[399]==0
    run(*end_args,"--soloClusterCBfile","unknown",ok=False)
    # Statistics include rejected barcodes and intronic reads. A corrected
    # barcode is counted after looking for exact matches in later batches.
    run(*args, "--soloUMIdedup", "Exact", "--soloCellReadStats", "Standard",
        "--genomeChrSetMitochondrial", "chr1")
    rows = (root / "Solo.out/Gene/CellReads.stats").read_text().splitlines()
    fields = rows[0].split()
    cells = {row.split()[0]: dict(zip(fields[1:], map(int, row.split()[1:]))) for row in rows[1:]}
    assert cells["CBnotInPasslist"]["cbMatch"] == 2 and cells["CBnotInPasslist"]["countedU"] == 0
    assert cells["TCAG"]["cbMMunique"] == 1 and cells["TCAG"]["countedU"] == 2
    assert cells["ACGT"]["mito"] == 5 and cells["ACGT"]["exonic"] == 4
    assert cells["ACGT"]["nUMIunique"] == 3 and cells["ACGT"]["nGenesUnique"] == 1
    run(*args, "--soloCellReadStats", "unknown", ok=False)
    # Adapter-relative coordinates include both ends. The first whitelist
    # varies fastest in the Cartesian product. Reject two erroneous parts.
    (root / "part2").write_text("TGCT\nAGTC\n")
    write("complex.fq", [left + "GGAATA" + right + umi for left, right, umi in [
        ("ACGT","AGTC","AGTC"), ("TCAT","TGCT","GCTA"), ("TCAG","TGCT","GTAC"),
        ("TCAT","TGCC","GCTC"), ("CTAA","AGTC","TAGC")]])
    write("ccdna.fq", [genome[1300:1400]] * 5)
    complex_args = ["--readFilesIn", "ccdna.fq", "complex.fq", "--soloType", "CB_UMI_Complex",
                    "--soloCBwhitelist", "whitelist", "part2", "--soloCBposition", "0_0_2_-1", "3_1_3_4",
                    "--soloUMIposition", "3_5_1_0", "--soloAdapterSequence", "GGAATA",
                    "--soloUMIdedup", "Exact", "--outSAMtype", "None", "--soloCellFilter", "None",
                    "--soloCBmatchWLtype"]
    for mode, last in [("1MM", 2), ("Exact", 1), ("EditDist_2", 3)]:
        run(*complex_args, mode)
        assert matrix("Gene/raw") == ["1 6 3", "1 1 1", "1 2 1", f"1 6 {last}"]
        assert (root / "Solo.out/Gene/raw/barcodes.tsv").read_text().splitlines() == [
            left + "_" + right for right in ("AGTC", "TGCT") for left in ("ACGT", "CTAA", "TCAG")]
    run(*complex_args, "1MM_multi", ok=False)
    run(*complex_args, "1MM", "--soloUMIposition", "4_0_3_4", ok=False)
    # A fully intronic read counts in both priority modes. A read which
    # merely overlaps the beginning of the gene only counts in GeneFull.
    priority = ["GeneFull_Ex50pAS", "GeneFull_ExonOverIntron", "Gene", "GeneFull"]
    pos = args.index("--soloFeatures")
    combined_args = [*args[:pos+1], *priority, *args[pos+3:], "--soloUMIdedup", "Exact"]
    write("reads.fq", [genome[1300:1400]] * 7 + [genome[950:1050], genome[4000:4100]])
    write("barcode.fq", [*cb[:7], "ACGTTAGA", cb[8]])
    run(*combined_args)
    for name in priority[:2]:
        assert matrix(name+"/raw") == ["1 3 2", "1 1 4", "1 3 2"]
    assert matrix("GeneFull/raw") == ["1 3 2", "1 1 5", "1 3 2"]
    assert matrix("Gene/raw") == ["1 3 2", "1 1 3", "1 3 2"]
    run(*combined_args, "--soloStrand", "Reverse")
    for name in priority:
        assert matrix(name+"/raw") == ["1 3 0"]
    write("reads.fq", [genome[1300:1400]] * 8 + [genome[4000:4100]])
    write("barcode.fq", cb)
    run(*args, "--soloUMIdedup", "Exact")
    # One molecule has one exonic and one intronic read for transcript t.
    # It contributes once to the unspliced matrix after intersection.
    write("velocity.fq", [genome[1300:1400], genome[1400:1500], genome[4100:4200],
                          genome[1950:2050], genome[5100:5200]])
    write("vcb.fq", ["ACGTCGTA", "ACGTAGTC", "ACGTAGTC", "ACGTTGAC", "ACGTTCGA"])
    vel = ["--readFilesIn", "velocity.fq", "vcb.fq", *args[3:pos],
           "--soloUMIdedup", "Exact", "--soloCellFilter", "TopCells", 0,
           "--outSAMtype", "None", "--soloFeatures", "Velocyto"]
    run(*vel, ok=False)
    run(*vel, "Gene")
    for name, count in [("spliced", 1), ("unspliced", 3), ("ambiguous", 0)]:
        for sub, cols in [("raw", 3), ("filtered", 1)]:
            path = root / "Solo.out/Velocyto" / sub / (name+".mtx")
            assert path.read_text().splitlines()[2:] == [f"1 {cols} 1", f"1 1 {count}"]
    run(*args, "--soloUMIdedup", "Exact")
    # Project a spliced merged read back to a pair. The rightmost block
    # of mate 1 lies beyond the transcript while mate 2 ends in its intron.
    donor = genome.index("GT", 4500)
    acceptor = genome.index("AG", 12000)+2
    write("left.fq", [genome[donor-65:donor]+genome[acceptor:acceptor+75]])
    rev = genome[donor-140:donor].translate(str.maketrans("ACGT", "TGCA"))[::-1]
    write("right.fq", [rev])
    write("vpair.fq", ["ACGTTCGA"])
    run("--readFilesIn", "left.fq", "right.fq", "vpair.fq", *args[3:pos],
        "--peOverlapNbasesMin", 10, "--soloFeatures", "Gene", "Velocyto",
        "--soloCellFilter", "None", "--soloUMIdedup", "Exact")
    lines = [x.split("\t") for x in (root / "Aligned.out.sam").read_text().splitlines()
             if not x.startswith("@")]
    assert len(lines) == 2 and "N" in lines[0][5], lines
    data = (root / "Solo.out/Velocyto/raw/unspliced.mtx").read_text().splitlines()[2:]
    assert data == ["1 3 1", "1 1 1"], data
    run(*args, "--soloUMIdedup", "Exact")
    # SmartSeq uses the input file as the cell identity. Reads with identical extended endpoints
    # collapse within a file and occupy separate columns across files.
    (root / "manifest").write_text("reads.fq\t-\tfirst\nreads.fq\t-\tsecond\n")
    smart = ["--readFilesManifest", "manifest", "--soloType", "SmartSeq",
             "--outSAMtype", "None", "--soloCellFilter", "None", "--runThreadN", 2]
    run(*smart, ok=False)
    run(*smart, "--soloUMIdedup", "NoDedup", "Exact")
    raw = root / "Solo.out/Gene/raw"
    assert (raw / "barcodes.tsv").read_text().splitlines() == ["first", "second"]
    for label, count in [("NoDedup", 8), ("Exact", 1)]:
        assert (raw / f"umiDedup-{label}.mtx").read_text().splitlines()[2:] == [
            "1 2 2", f"1 1 {count}", f"1 2 {count}"]
    run(*args, "--soloUMIdedup", "Exact")
    # Correcting or retaining UMIs must use the same input histogram.
    run(*args, "--soloUMIdedup", "Exact", "1MM_All", "NoDedup")
    assert (raw / "umiDedup-Exact.mtx").read_text().splitlines()[3:] == ["1 1 3", "1 3 2"]
    assert (raw / "umiDedup-1MM_All.mtx").read_text().splitlines()[3:] == ["1 1 2", "1 3 2"]
    assert (raw / "umiDedup-NoDedup.mtx").read_text().splitlines()[3:] == ["1 1 4", "1 3 2"]
    run(*args, "--soloUMIdedup", "1MM_CR", "Exact", "--soloUMIfiltering", "MultiGeneUMI_CR", ok=False)
    run(*args, "--soloUMIdedup", "Exact")
    # Barcode tags are read before filtering the tags to copy to output.
    def sam_row(i, bc):
        pos = 4000 if i == 8 else 1300
        return (f"r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{genome[pos:pos+100]}\t{'I'*100}"
                f"\tCR:Z:{bc[:4]}\tUR:Z:{bc[4:]}\tCY:Z:IIII\tUY:Z:HHHH\n")

    (root / "input.sam").write_text("".join(sam_row(i, bc) for i, bc in enumerate(cb)))
    sam_args = ["--readFilesIn", "input.sam", "--readFilesType", "SAM", "SE",
                "--soloInputSAMattrBarcodeSeq", "CR", "UR", "--readFilesSAMattrKeep", "None",
                *args[3:], "--soloUMIdedup", "Exact"]
    run(*sam_args, "--soloInputSAMattrBarcodeQual", "CY", "UY")
    assert matrix("Gene/raw") == ["1 3 2", "1 1 3", "1 3 2"]
    run(*sam_args, "--soloInputSAMattrBarcodeQual", "CY", ok=False)
    run(*sam_args, "--soloInputSAMattrBarcodeQual", "CY", "XX", ok=False)
    # Variable-length cell identifiers are independent of UMI length. The
    # first label occurs twice and has one distinct UMI.
    labels = ["lane.B-2", "batch:1", "lane.B-2"]
    (root / "labels.sam").write_text("".join(
        sam_row(i, "ACGT" + "TCAG").replace("CR:Z:ACGT", "CR:Z:" + label)
        for i, label in enumerate(labels)))
    tagged = ["--readFilesIn", "labels.sam", "--readFilesType", "SAM", "SE",
              "--soloInputSAMattrBarcodeSeq", "CR", "UR", "--soloType", "CB_UMI_Simple",
              "--soloCBtype", "String", "--soloUMIlen", 4, "--soloCellFilter", "None",
              "--outSAMtype", "None", "--runThreadN", 3]
    run(*tagged, "--soloCBwhitelist", "None")
    assert (root / "Solo.out/Gene/raw/barcodes.tsv").read_text().splitlines() == labels[:2]
    assert matrix("Gene/raw") == ["1 2 2", "1 1 1", "1 2 1"]
    run(*tagged, "--soloCBwhitelist", "whitelist", ok=False)
    run(*args, "--readQualityScoreBase", 64)
    summary = (root / "Solo.out/Gene/Summary.csv").read_text().splitlines()
    assert "Q30 Bases in CB+UMI,0" in summary and "Q30 Bases in RNA read,0" in summary

    # Read the inline barcode in original coordinates. Compute RNA Q30 over the retained bases
    # after clipping.
    embedded = ["--readFilesIn", "combined.fq", *args[3:], "--soloBarcodeMate", 1]
    combined = root / "combined.fq"
    combined.write_text("".join(
        f"@r{i}\n{bc}{genome[pos:pos+100]}\n+\n{'!'*8}{'I'*100}\n"
        for i, bc in enumerate(cb) for pos in [4000 if i == 8 else 1300]))
    run(*embedded, ok=False)
    run(*embedded, "--clip5pNbases", 8, "--soloUMIdedup", "Exact")
    assert matrix("Gene/raw") == ["1 3 2", "1 1 3", "1 3 2"]
    summary = (root / "Solo.out/Gene/Summary.csv").read_text()
    assert "Q30 Bases in RNA read,1" in summary and "Q30 Bases in CB+UMI,0" in summary, summary
    combined.write_text("@short\nACG\n+\nIII\n")
    run(*embedded, "--clip5pNbases", 8)
    assert matrix("Gene/raw") == ["1 3 0"]
    run(*args, "--twopassMode", "Basic")
    assert matrix("Gene/raw") == ["1 3 2", "1 1 2", "1 3 2"]
    assert not (root / "_STARpass1" / "Solo.out").exists()
    # Preserve original barcodes in unsorted output. The corrected tags
    # depend on all reads, including the later exact match to TCAG.
    bam_args = args[:-2] + ["--outSAMtype", "BAM", "Unsorted", "SortedByCoordinate",
                            "--outSAMattributes", "CR", "UR", "CB", "UB", "GX", "GN"]
    run(*bam_args)
    with gzip.open(root / "Aligned.out.bam", "rb") as plain:
        data = plain.read()
        assert b"CRZTCAT\0" in data and b"CBZTCAG\0" not in data
    with gzip.open(root / "Aligned.sortedByCoord.out.bam", "rb") as ordered:
        data = ordered.read()
        assert data.count(b"CBZTCAG\0") == 2 and data.count(b"CBZ-\0UBZ-\0") == 2
        assert data.count(b"UBZAGTC\0") == 3 and data.count(b"GXZg\0") == 8
    run(*args[:-2], "--outSAMtype", "BAM", "Unsorted", "--outSAMattributes", "UB", ok=False)
    run(*args, "--soloBarcodeReadLength", 10, ok=False)
    write("barcode.fq", cb[:-1])
    run(*args, ok=False)

    # Offline filtering must cover the same columns through the final occupied column. Test error
    # handling for an incomplete barcode list and a truncated matrix.
    run("--runMode", "soloCellFiltering", "Solo.out/Gene/raw/", "offline/",
        "--soloCellFilter", "TopCells", 0)
    for name in ("features.tsv", "barcodes.tsv", "matrix.mtx"):
        assert (root / "offline" / name).read_bytes() == (
            root / "Solo.out/Gene/filtered" / name).read_bytes()
    (root / "offline/matrix.mtx").write_text("1 2 2\n1 1 5\n")
    run("--runMode", "soloCellFiltering", "offline/", "bad/", ok=False)

    # Ordered integer entries can span a buffer; mixed whitespace, real
    # counts and unsorted rows must also preserve sparse column numbers.
    raw = root / "offline"
    cells = ["--runMode", "soloCellFiltering", "offline/", "out/", "--soloCellFilter", "TopCells", 3]
    (raw / "barcodes.tsv").write_text("A\nB\nC\n")
    (raw / "features.tsv").write_text("a\ta\nb\tb\n")
    for data in ["1 1 3\n2 1 5\n2 3 6\n", "2 3 6\n1 1 3\n2 1 5\n",
                 "1\t1 2.5\n2 1 4.9\n2 3 6e0", "2 1 5\n1 1 3\n2 3 6\n"]:
        (raw / "matrix.mtx").write_text("2 3 3\n" + data)
        run(*cells)
        assert (root / "out/barcodes.tsv").read_text() == "A\nC\n"
        assert (root / "out/matrix.mtx").read_text().splitlines()[2:] == [
            "2 2 3", "1 1 3", "2 1 5", "2 2 6"]
    lines = "".join(f"{i} 1 {i}\n" for i in range(1, 40001))
    (raw / "features.tsv").write_text("g\tg\n" * 40000)
    (raw / "matrix.mtx").write_text("40000 3 40000\n" + lines)
    run(*cells)
    assert (root / "out/matrix.mtx").read_text().split("\n", 3)[-1] == lines
    for bad_row in ["0 1 1\n", "1 4 1\n", "3 1 1\n", "1 1 -1\n", "1 1 4294967296\n",
                    "1 1 1\n2 1 2\n", "1 1 nan\n", "1 1 "]:
        (raw / "matrix.mtx").write_text("2 3 1\n" + bad_row)
        run(*cells, ok=False)

    # Rejoin two exons in transcript coordinates, including the reverse
    # complement on the opposite strand. The genomic CIGAR has a 7 kb gap.
    gtf = (root / "genes.gtf").read_text()
    other = gtf.replace('\t+\t', '\t-\t').replace('"g"', '"g2"').replace('"t"', '"u"')
    (root / "both.gtf").write_text(gtf+other)
    # Both UMIs have equally ambiguous support for two genes. Each UMI contributes 0.5 to each
    # gene, even with NoDedup.
    write("multi.fq", [genome[1300:1400]] * 3)
    write("mcb.fq", ["ACGTAGTC", "ACGTAGTC", "ACGTGCTA"])
    methods = ["Uniform", "Rescue", "PropUnique", "EM"]
    multi = ["--readFilesIn", "multi.fq", "mcb.fq", *args[3:pos],
             "--sjdbGTFfile", "both.gtf", "--sjdbOverhang", 99, "--soloStrand", "Unstranded",
             "--outSAMtype", "None", "--soloCellFilter", "None", "--soloMultiMappers", *methods]
    run(*multi, "--soloUMIdedup", "Exact", "NoDedup")
    for method in methods:
        for mode in ("Exact", "NoDedup"):
            path = root / "Solo.out/Gene/raw" / f"UniqueAndMult-{method}_umiDedup-{mode}.mtx"
            assert path.read_text().splitlines()[2:] == ["2 3 2", "1 1 1", "2 1 1"]
    run(*multi, "--soloMultiMappers", "BadMode", ok=False)
    write("spliced.fq", [genome[1940:2000]+genome[9000:9040]])
    write("sjcb.fq", ["ACGTAGTC"])
    sjargs = ["--readFilesIn", "spliced.fq", "sjcb.fq", *args[3:args.index("--soloFeatures")],
              "--soloFeatures", "SJ", "--outSAMtype", "None"]
    run(*sjargs)
    assert matrix("SJ/raw") == ["1 3 1", "1 1 1"]
    assert (root / "Solo.out/SJ/raw/features.tsv").read_bytes() == (root / "SJ.out.tab").read_bytes()
    assert not (root / "Solo.out/SJ/filtered").exists()
    run(*sjargs, "--outSJtype", "None", ok=False)
    run("--readFilesIn", "spliced.fq", "--outSAMtype", "None", "--quantMode", "TranscriptomeSAM",
        "--sjdbGTFfile", "both.gtf", "--sjdbOverhang", 99)
    with gzip.open(root / "Aligned.toTranscriptome.out.bam", "rb") as stream:
        def word():
            return struct.unpack("<i", stream.read(4))[0]

        assert stream.read(4) == b"BAM\x01"
        stream.read(word())
        refs = []
        for _ in range(word()):
            refs.append(stream.read(word()).rstrip(b"\0"))
            assert word() == 2000
        assert set(refs) == {b"t", b"u"}
        primary = 0
        positions = {}
        for _ in refs:
            record = stream.read(word())
            ref, pos, info, flags = struct.unpack_from("<iiII", record)
            assert flags & 65535 == 1
            assert struct.unpack_from("<I", record, 32 + (info & 255))[0] == 100 << 4
            primary += not (flags >> 16 & 256)
            positions[refs[ref]] = (pos, bool(flags >> 16 & 16))
        assert stream.read() == b"" and primary == 1
        assert positions == {b"t": (940, False), b"u": (960, True)}, positions
