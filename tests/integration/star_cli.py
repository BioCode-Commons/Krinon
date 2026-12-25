"""Exercise STAR-style arguments through real index building and SE/PE mapping."""
from pathlib import Path
import gzip
import random
import subprocess
import sys
import tempfile


binary = Path(sys.argv[1]).resolve()
star = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None


def run(*args, ok=True, cwd=None):
    result = subprocess.run([str(binary), *map(str, args)], cwd=cwd,
                            capture_output=True, text=True, timeout=60)
    assert (result.returncode == 0) == ok, (args, result.stdout, result.stderr)
    return result


def records(path):
    return [line for line in path.read_text().splitlines() if not line.startswith("@")]


def statistics(path):
    return [line.split("|", 1) for line in path.read_text().splitlines()
            if "|" in line and not any(key in line for key in ("time", "speed", "Started", "Finished"))]


with tempfile.TemporaryDirectory(prefix="krinon-star-cli-") as temp:
    root = Path(temp)
    rng = random.Random(23)
    genome = "".join(rng.choice("ACGT") for _ in range(4000))
    fasta = root / "genome.fa"
    fasta.write_text(">chr1\n" + genome + "\n")
    mates = [root / "mate1.fastq", root / "mate2.fastq"]
    revcomp = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    for mate, seq in zip(mates, (genome[100:200], revcomp(genome[250:350]))):
        mate.write_text("@mapped\n" + seq + "\n+\n" + "I" * 100 +
                        "\n@unmapped\n" + "N" * 100 + "\n+\n" + "I" * 100 + "\n")
    index = root / "GenomeDir"
    # runMode need not be the first option; omitted genomeDir uses STAR's default.
    run("--genomeFastaFiles", fasta, "--runMode", "genomeGenerate",
        "--genomeSAindexNbases", 3, "--genomeChrBinNbits", 8, "--runThreadN", 2,
        "--sjdbGTFtagExonParentGeneType", "gene_type", "gene_biotype",
        "--sjdbGTFfile", "-", "--sjdbOverhang", 100, "--sjdbGTFchrPrefix", "-", cwd=root)
    if star:
        subprocess.run([str(star), "--runMode", "genomeGenerate", "--genomeDir", str(root / "star-index"),
                        "--genomeFastaFiles", str(fasta), "--genomeSAindexNbases", "3",
                        "--genomeChrBinNbits", "8", "--runThreadN", "2"],
                       cwd=root, check=True, capture_output=True, timeout=60)
    # Recover original orientations and pair by flag even when the input
    # is ordered mate 2, mate 1. Re-align the output BAM without samtools.
    sam_input = root / "query.sam"
    one = f"q\t77\t*\t0\t0\t*\t*\t0\t0\t{genome[100:200]}\t{'H'*100}\tXI:i:1\tRG:Z:keep\n"
    two = f"q\t157\t*\t0\t0\t*\t*\t0\t0\t{genome[250:350]}\t{'I'*100}\tXI:i:2\tRG:Z:keep\n"
    sam_input.write_text("@HD\tVN:1.6\n" + two + one)
    args = ["--genomeDir", index, "--readFilesType", "SAM", "PE", "--readFilesIn", sam_input]
    run(*args, "--outSAMtype", "BAM", "Unsorted", "--readFilesSAMattrKeep", "XI", cwd=root)
    binary_input = root / "Aligned.out.bam"
    text = run("--genomeDir", index, "--readFilesType", "BAM", "PE",
               "--readFilesIn", binary_input, "--outStd", "SAM", cwd=root).stdout
    lines = [x.split("\t") for x in text.splitlines() if not x.startswith("@")]
    assert [x[3] for x in lines] == ["101", "251"], lines
    assert all(f"XI:i:{i}" in x and "RG:Z:keep" not in x for i, x in enumerate(lines, 1))
    sam_input.write_text(one + one)
    run(*args, ok=False, cwd=root)
    sam_input.write_text(one + two.replace("q\t", "other\t"))
    run(*args, ok=False, cwd=root)
    sam_input.write_text(one)
    run(*args, ok=False, cwd=root)

    # The SAM sequence spans the raw read. Only the insert contributes to mapping.
    clipped = root / "clipped.fq"
    tso = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    for tail, options in [
            (adapter[:25], ["--clip5pNbases", 29, "--clip5pAfterAdapterNbases", 1,
                            "--clip3pAdapterSeq", adapter, "--clip3pAdapterMMp", 0]),
            ("A"*25, ["--clipAdapterType", "CellRanger4"]),
            ("A"*25, ["--clip5pNbases", 30, "--clip3pAdapterSeq", "polyA", "--clip3pAdapterMMp", 0])]:
        seq = tso + genome[129:229] + tail
        clipped.write_text("@test\n" + seq + "\n+\n" + "I"*len(seq) + "\n")
        run("--genomeDir", index, "--readFilesIn", clipped, *options, cwd=root)
        row, = records(root / "Aligned.out.sam")
        fields = row.split("\t")
        assert fields[3] == "130" and fields[5] == "30S100M25S" and fields[9] == seq, row
    run("--genomeDir", index, "--readFilesIn", clipped, "--clip3pNbases", -2, ok=False, cwd=root)

    for paired in (False, True):
        reads = mates if paired else mates[:1]
        legacy = root / ("paired.sam" if paired else "single.sam")
        run("alignPairedSam" if paired else "alignSingleSam", index, *reads, legacy,
            "--threads", 1)
        for threads in (1, 2):
            prefix = str(root / "nested" / f"{paired}-{threads}.")
            args = ["--readFilesIn", *reads, "--genomeDir", index,
                    "--outFileNamePrefix", prefix, "--runThreadN", threads,
                    "--outSAMtype", "SAM", "--outSAMunmapped", "Within",
                    "--outSAMorder", "Paired"]
            run(*args, *([] if paired else ["--profile-stages"]))
            assert records(Path(prefix + "Aligned.out.sam")) == records(legacy)
            assert Path(prefix + "SJ.out.tab").read_bytes() == Path(str(legacy) + ".SJ.out.tab").read_bytes()
            assert statistics(Path(prefix + "Log.final.out")) == statistics(Path(str(legacy) + ".Log.final.out"))
        # Default prefix './', default mode alignReads and unmapped mode None.
        out = root / ("default-pe" if paired else "default-se")
        out.mkdir()
        run("--genomeDir", index, "--readFilesIn", *reads, cwd=out)
        expected = [line for line in records(legacy) if not int(line.split("\t")[1]) & 4]
        assert expected and records(out / "Aligned.out.sam") == expected
        assert statistics(out / "Log.final.out") == statistics(Path(str(legacy) + ".Log.final.out"))
        assert (out / "SJ.out.tab").exists()
        if star:
            for mode in ("None", "Within"):
                prefix = str(root / f"star-{paired}-{mode}.")
                subprocess.run([str(star), "--genomeDir", str(root / "star-index"),
                                "--readFilesIn", *map(str, reads), "--runThreadN", "2",
                                "--outSAMunmapped", mode, "--outSAMorder", "Paired",
                                "--outFileNamePrefix", prefix],
                               cwd=root, check=True, capture_output=True, timeout=60)
                actual = legacy if mode == "Within" else out / "Aligned.out.sam"
                assert records(Path(prefix + "Aligned.out.sam")) == records(actual)
                assert statistics(Path(prefix + "Log.final.out")) == statistics(out / "Log.final.out")
                assert Path(prefix + "SJ.out.tab").read_bytes() == (out / "SJ.out.tab").read_bytes()
    # A shorter mate contained in the longer one exercises the projection
    # back to PE on both strands. One mismatching base over 100 matching
    # bases passes the default ratio, while 1 over 99 does not.
    pairs = []
    for n in (100, 101):
        a = genome[500:650]
        for error in ("exact", "mismatch", "N"):
            b = a[20:20+n]
            if error != "exact":
                replacement = "N" if error == "N" else ("G" if b[30] != "G" else "T")
                b = b[:30] + replacement + b[31:]
            pairs.extend([(a, revcomp(b)), (revcomp(b), a)])
    pairs.append((genome[100:200], revcomp(genome[250:350])))  # no overlap
    for i, mate in enumerate(mates):
        mate.write_text("".join(f"@r{j}\n{pair[i]}\n+\n{'I' * len(pair[i])}\n"
                                 for j, pair in enumerate(pairs)))
    def overlap_rows(minimum, ratio=None):
        args = ["--peOverlapNbasesMin", str(minimum)]
        if ratio is not None:
            args.extend(["--peOverlapMMp", str(ratio)])
        legacy = root / "overlap.sam"
        run("alignPairedSam", index, *mates, legacy, *args)
        options = ["--readFilesIn", *map(str, mates), "--outSAMunmapped", "Within", *args]
        run("--genomeDir", index, *options, cwd=root)
        actual = records(root / "Aligned.out.sam")
        assert actual == records(legacy)
        if star:
            subprocess.run([star, "--genomeDir", root / "star-index", *options],
                           cwd=root, check=True, capture_output=True, timeout=60)
            assert actual == records(root / "Aligned.out.sam")
        return [actual[i:i+2] for i in range(0, len(actual), 2)]

    disabled = overlap_rows(0)
    enabled = overlap_rows(20)
    assert enabled == overlap_rows(20, 0.01)
    exact = overlap_rows(20, 0)
    assert enabled != disabled and enabled[-1] == disabled[-1]
    assert enabled[2:6] == disabled[2:6] and enabled[8:12] != disabled[8:12]
    assert exact[8:12] == disabled[8:12]
    for flag, token in (("--peOverlapNbasesMin", "-1"), ("--peOverlapNbasesMin", "1x"),
                        ("--peOverlapMMp", "nan"), ("--peOverlapMMp", "-0.1"),
                        ("--peOverlapMMp", "1")):
        run("--genomeDir", index, "--readFilesIn", *mates, flag, token, ok=False, cwd=root)
        run("alignPairedSam", index, *mates, root / "invalid.sam", flag, token, ok=False)

    # Per-input annotations must survive memoization and batch reordering.
    lanes = [root / "lane1.fq", root / "lane2.fq"]
    for lane, seq in enumerate((genome[100:200], revcomp(genome[250:350]))):
        lanes[lane].write_text(
            f"@mapped/{lane+1} {lane+1}:Y:0:ABC\n{seq}\n+\n{'I'*100}\n"
            f"@unmapped/{lane+1} extra\n{'N'*100}\n+\n{'I'*100}\n")
    # Recover original orientations and pair by flag even when the input
    # is ordered mate 2, mate 1. Re-align the output BAM without samtools.
    sam_input = root / "query.sam"
    one = f"q\t77\t*\t0\t0\t*\t*\t0\t0\t{genome[100:200]}\t{'H'*100}\tXI:i:1\tRG:Z:keep\n"
    two = f"q\t157\t*\t0\t0\t*\t*\t0\t0\t{genome[250:350]}\t{'I'*100}\tXI:i:2\tRG:Z:keep\n"
    sam_input.write_text("@HD\tVN:1.6\n" + two + one)
    args = ["--genomeDir", index, "--readFilesType", "SAM", "PE", "--readFilesIn", sam_input]
    run(*args, "--outSAMtype", "BAM", "Unsorted", "--readFilesSAMattrKeep", "XI", cwd=root)
    binary_input = root / "Aligned.out.bam"
    text = run("--genomeDir", index, "--readFilesType", "BAM", "PE",
               "--readFilesIn", binary_input, "--outStd", "SAM", cwd=root).stdout
    lines = [x.split("\t") for x in text.splitlines() if not x.startswith("@")]
    assert [x[3] for x in lines] == ["101", "251"], lines
    assert all(f"XI:i:{i}" in x and "RG:Z:keep" not in x for i, x in enumerate(lines, 1))
    sam_input.write_text(one + one)
    run(*args, ok=False, cwd=root)
    sam_input.write_text(one + two.replace("q\t", "other\t"))
    run(*args, ok=False, cwd=root)
    sam_input.write_text(one)
    run(*args, ok=False, cwd=root)

    # The SAM sequence spans the raw read. Only the insert contributes to mapping.
    clipped = root / "clipped.fq"
    tso = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    for tail, options in [
            (adapter[:25], ["--clip5pNbases", 29, "--clip5pAfterAdapterNbases", 1,
                            "--clip3pAdapterSeq", adapter, "--clip3pAdapterMMp", 0]),
            ("A"*25, ["--clipAdapterType", "CellRanger4"]),
            ("A"*25, ["--clip5pNbases", 30, "--clip3pAdapterSeq", "polyA", "--clip3pAdapterMMp", 0])]:
        seq = tso + genome[129:229] + tail
        clipped.write_text("@test\n" + seq + "\n+\n" + "I"*len(seq) + "\n")
        run("--genomeDir", index, "--readFilesIn", clipped, *options, cwd=root)
        row, = records(root / "Aligned.out.sam")
        fields = row.split("\t")
        assert fields[3] == "130" and fields[5] == "30S100M25S" and fields[9] == seq, row
    run("--genomeDir", index, "--readFilesIn", clipped, "--clip3pNbases", -2, ok=False, cwd=root)

    for paired in (False, True):
        files = [str(p)+","+str(p) for p in lanes[:1+paired]]
        prefix = str(root / ("attrs-pe." if paired else "attrs-se."))
        run("--genomeDir", index, "--readFilesIn", *files, "--runThreadN", 4,
            "--outFileNamePrefix", prefix, "--outSAMattributes", "NM", "MD", "MC", "HI",
            "--outSAMattrRGline", "ID:first", "SM:a", ",", "ID:second", "SM:b",
            "--outSAMattrIHstart", 0, "--outSAMmapqUnique", 42, "--outReadsUnmapped", "Fastx",
            "--outSAMorder", "PairedKeepInputOrder")
        output = [r.split("\t") for r in records(Path(prefix+"Aligned.out.sam"))]
        assert len(output) == 2*(1+paired)
        for i,r in enumerate(output):
            assert r[0] == "mapped" and int(r[1]) & 512 and r[4] == "42"
            rg = "first" if i < 1+paired else "second"
            assert r[11:] == ["NM:i:0", "MD:Z:100", *(["MC:Z:100M"] if paired else []),
                              "HI:i:0", "RG:Z:"+rg], r
        for m in range(1+paired):
            fastq = Path(prefix+"Unmapped.out.mate"+str(m+1)).read_text().splitlines()
            assert fastq == [f"@unmapped {m}:N: " + (" 00" if paired else ""),
                             "N"*100, "+", "I"*100]*2
    # Read the same input through each transport and verify the converted
    # qualities as well as the per-file metadata of unmapped records.
    compressed = root / "lane.gz"
    compressed.write_bytes(gzip.compress(lanes[0].read_bytes()))
    opts = ["--genomeDir", index, "--runThreadN", 4, "--outSAMunmapped", "Within",
            "--outReadsUnmapped", "Fastx", "--outQSconversionAdd", "-50"]
    run(*opts, "--readFilesIn", lanes[0], cwd=root)
    expected = records(root / "Aligned.out.sam")
    assert expected[0].split("\t")[10] == "!"*100
    for args in ([compressed], [compressed, "--readFilesCommand", "zcat"],
                 [lanes[0], "--readFilesCommand", "/bin/cat"]):
        run(*opts, "--readFilesIn", *args, cwd=root)
        assert records(root / "Aligned.out.sam") == expected
    manifest = root / "manifest"
    manifest.write_text("lane1.fq\t-\tfirst\nlane.gz\t-\tID:second\tSM:sample\n")
    run(*opts, "--readFilesManifest", manifest, "--readFilesPrefix", str(root)+"/",
        "--outSAMattributes", "RG", "--outSAMorder", "PairedKeepInputOrder", cwd=root)
    assert [r.split("\t")[-1] for r in records(root / "Aligned.out.sam")] == [
        "RG:Z:first", "RG:Z:first", "RG:Z:second", "RG:Z:second"]
    fa = root / "reads.fa"
    fa.write_text(">mapped\n"+genome[100:156]+"\n"+genome[156:200]+"\n>unmapped\n"+"N"*100)
    run(*opts, "--readFilesIn", fa, cwd=root)
    assert [r.split("\t")[10] for r in records(root / "Aligned.out.sam")] == ["*", "*"]
    assert (root / "Unmapped.out.mate1").read_text().splitlines() == [">unmapped 0:N: ", "N"*100]
    bad = root / "bad.gz"
    bad.write_bytes(compressed.read_bytes()[:-5])
    short = root / "short.fa"
    short.write_text(">one\nAAAA\n")
    for args in ([bad], [lanes[0], "--readFilesCommand", "/bin/false"], [short, fa]):
        run(*opts, "--readFilesIn", *args, ok=False, cwd=root)
    # Exercise multiple batches, all IO aliases, normal/profile paths and PE.
    for mate_number, mate in enumerate(mates):
        with mate.open("w") as out:
            for i in range(12000):
                offset=100+i%3000
                seq=genome[offset:offset+100]
                if mate_number: seq=revcomp(seq)
                out.write(f"@r{i}/{mate_number+1}\n{seq}\n+\n{'I'*100}\n")
    # Recover original orientations and pair by flag even when the input
    # is ordered mate 2, mate 1. Re-align the output BAM without samtools.
    sam_input = root / "query.sam"
    one = f"q\t77\t*\t0\t0\t*\t*\t0\t0\t{genome[100:200]}\t{'H'*100}\tXI:i:1\tRG:Z:keep\n"
    two = f"q\t157\t*\t0\t0\t*\t*\t0\t0\t{genome[250:350]}\t{'I'*100}\tXI:i:2\tRG:Z:keep\n"
    sam_input.write_text("@HD\tVN:1.6\n" + two + one)
    args = ["--genomeDir", index, "--readFilesType", "SAM", "PE", "--readFilesIn", sam_input]
    run(*args, "--outSAMtype", "BAM", "Unsorted", "--readFilesSAMattrKeep", "XI", cwd=root)
    binary_input = root / "Aligned.out.bam"
    text = run("--genomeDir", index, "--readFilesType", "BAM", "PE",
               "--readFilesIn", binary_input, "--outStd", "SAM", cwd=root).stdout
    lines = [x.split("\t") for x in text.splitlines() if not x.startswith("@")]
    assert [x[3] for x in lines] == ["101", "251"], lines
    assert all(f"XI:i:{i}" in x and "RG:Z:keep" not in x for i, x in enumerate(lines, 1))
    sam_input.write_text(one + one)
    run(*args, ok=False, cwd=root)
    sam_input.write_text(one + two.replace("q\t", "other\t"))
    run(*args, ok=False, cwd=root)
    sam_input.write_text(one)
    run(*args, ok=False, cwd=root)

    # The SAM sequence spans the raw read. Only the insert contributes to mapping.
    clipped = root / "clipped.fq"
    tso = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    for tail, options in [
            (adapter[:25], ["--clip5pNbases", 29, "--clip5pAfterAdapterNbases", 1,
                            "--clip3pAdapterSeq", adapter, "--clip3pAdapterMMp", 0]),
            ("A"*25, ["--clipAdapterType", "CellRanger4"]),
            ("A"*25, ["--clip5pNbases", 30, "--clip3pAdapterSeq", "polyA", "--clip3pAdapterMMp", 0])]:
        seq = tso + genome[129:229] + tail
        clipped.write_text("@test\n" + seq + "\n+\n" + "I"*len(seq) + "\n")
        run("--genomeDir", index, "--readFilesIn", clipped, *options, cwd=root)
        row, = records(root / "Aligned.out.sam")
        fields = row.split("\t")
        assert fields[3] == "130" and fields[5] == "30S100M25S" and fields[9] == seq, row
    run("--genomeDir", index, "--readFilesIn", clipped, "--clip3pNbases", -2, ok=False, cwd=root)

    for paired in (False, True):
        expected=None
        for threads, io, profile in ((1,"pread",False),(32,"pread",False),
                                      (32,"mmap",False),(32,"buffered",not paired)):
            prefix=str(root/f"batches-{paired}-{threads}-{io}.")
            run("--genomeDir",index,"--readFilesIn",*(mates if paired else mates[:1]),
                "--outFileNamePrefix",prefix,"--runThreadN",threads,"--io-backend",io,
                "--outSAMunmapped","Within",*(["--profile-stages"] if profile else []))
            actual=(sorted(records(Path(prefix+"Aligned.out.sam"))),
                    Path(prefix+"SJ.out.tab").read_bytes(),statistics(Path(prefix+"Log.final.out")))
            if expected is None: expected=actual
            else: assert actual==expected, (paired,threads,io,profile)
    # The timed path opens the same input groups, clips the same bases and
    # applies one read limit across group boundaries.
    group = root / "two-reads.fastq"
    group.write_text("".join(f"@read{i}\n{genome[100+i:200+i]}\n+\n{'I'*100}\n" for i in range(2)))
    outputs = []
    for profile in (False, True):
        prefix = str(root / f"multifile-{profile}.")
        result = run("--genomeDir", index, "--readFilesIn", f"{group},{group}",
                     "--outFileNamePrefix", prefix, "--runThreadN", 2, "--readMapNumber", 3,
                     "--clip5pNbases", 3, "--outSAMunmapped", "Within",
                     "--outSAMorder", "PairedKeepInputOrder",
                     *(["--profile-stages"] if profile else []))
        rows = records(Path(prefix + "Aligned.out.sam"))
        assert len(rows) == 3 and rows[0] == rows[2] and "\t3S97M\t" in rows[0], rows
        assert ("stages_seconds seed=" in result.stderr) == profile
        outputs.append((rows, Path(prefix + "SJ.out.tab").read_bytes(),
                        statistics(Path(prefix + "Log.final.out"))))
    assert outputs[0] == outputs[1]
    for args in (["--outSAMorder", "invalid"], ["--runThreadN", "0"], ["--runThreadN", "x"], ["--genomeDir"],
                 ["--readFilesIn"], ["--readFilesIn", "a", "b", "c"],
                 ["--readFilesIn", "a,,b"], ["--outSAMtype", "BAM"],
                 ["--outSAMunmapped", "Within", "KeepPairs"],
                 ["--runMode", "unknown"], ["--unknown", "x"],
                 ["--readFilesIn", *mates, "--profile-stages"]):
        run(*args, ok=False, cwd=root)
print("STAR CLI: SE/PE, profiling, threads, prefixes, defaults and errors passed")
