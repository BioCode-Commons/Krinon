"""Check breakpoint coordinates, per-read barcodes and old/new output modes."""
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)

    def run(*args, ok=True, krinon=False, memo=None):
        if "--runMode" not in args and not krinon:
            args = (*args, "--seed-backend", "star", "--window-backend", "star", "--stitch-backend", "star")
        env = os.environ.copy()
        for key in ("KRINON_SE_MEMO", "KRINON_PE_MEMO"):
            if memo is None:
                env.pop(key, None)
            else:
                env[key] = memo
        p = subprocess.run([exe, *map(str, args)], cwd=root, env=env, capture_output=True, timeout=60)
        assert (p.returncode == 0) == ok, (args, p.stderr)
        if krinon:
            assert b"mapping_backends seed=krinon window=krinon stitch=krinon" in p.stderr, p.stderr
        return p.stderr

    rng = random.Random(1234)
    a, b = ("".join(rng.choices("ACGT", k=8000)) for _ in range(2))
    # A reverse-strand read spans two windows. The 118-base match in a
    # also has a matching 10-base tail, so the ordinary single-window
    # shortcut can discard the 32-base partner in b (one mismatch).
    segment = "".join(random.Random(930).choices("ACGT", k=150))
    mismatch = segment.translate(str.maketrans("ACGT", "CGTA"))
    a = a[:700] + segment[:118] + mismatch[118:140] + segment[140:] + a[850:]
    b = b[:818] + segment[118:139] + mismatch[139] + segment[140:] + b[850:]
    reverse = segment.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    (root / "two.fq").write_text(f"@two\n{reverse}\n+\n{'I' * 150}\n")
    (root / "genome.fa").write_text(f">a\n{a}\n>b\n{b}\n")
    run("--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", 5, "--genomeChrBinNbits", 10)
    # Make the boundary unambiguous and canonical.
    pos = a.index("GT", 2100)
    end = b.index("AG", 3100) + 2
    fusion = a[pos-74:pos] + b[end:end+76]
    reads = [fusion, a[300:450], fusion]
    cb = "AACCGGTTAACCGGTT"
    umis = ["ACACGTGTAC", "CGCGTTACGG", "CATTCAGGTT"]
    (root / "list").write_text(cb + "\n")
    for f, seqs in [("input", reads), ("barcode", [cb+u for u in umis])]:
        (root / f).write_text("".join(f"@q{i}\n{s}\n+\n{'I'*len(s)}\n" for i, s in enumerate(seqs)))
    common = ["--runThreadN", 3, "--chimSegmentMin", 12, "--chimJunctionOverhangMin", 12,
              "--chimOutType", "Junctions", "--outSAMtype", "None"]
    def check_junctions(m, solo=False):
        lines = (root / "Chimeric.out.junction").read_text().splitlines()
        hits = sorted(line.split("\t") for line in lines[bool(m):])
        assert len(hits) == 2, lines
        for i, hit in zip([0, 2], hits):
            assert hit[:7] == ["a", str(pos+1), "+", "b", str(end), "+", "1"], hit
            assert hit[9:14] == [f"q{i}", str(pos-73), "74M76S", str(end+1), "74S76M"], hit
            if solo:
                assert hit[-2:] == [cb, umis[i]], hit

    for m in [0, 10]:
        extra = ["barcode", "--soloType", "CB_UMI_Simple", "--soloCBwhitelist", "list",
                 "--soloFeatures", "SJ", "--soloCellFilter", "None"] if m else []
        run(*common, "--chimMultimapNmax", m, "--readFilesIn", "input", *extra)
        check_junctions(m, solo=bool(m))
    run(*common, "--readFilesIn", "input", "input", "--peOverlapNbasesMin", 10, ok=False)


    run("--chimSegmentMin", 12, "--chimOutType", "SeparateSAMold", "--readFilesIn", "input")
    rows = [x.split("\t") for x in (root / "Chimeric.out.sam").read_text().splitlines()
            if not x.startswith("@")]
    assert len(rows) == 4 and {x[0] for x in rows} == {"q0", "q2"}
    assert {int(x[1]) for x in rows} == {0, 256}
    import gzip
    for clip in ["SoftClip", "HardClip"]:
        run("--outSAMtype", "BAM", "SortedByCoordinate", "Unsorted", "--chimSegmentMin", 12,
            "--chimOutType", "WithinBAM", clip, "--chimMultimapNmax", 5, "--readFilesIn", "input")
        for name in ["Aligned.sortedByCoord.out.bam", "Aligned.out.bam"]:
            records = gzip.decompress((root / name).read_bytes())
            assert records.count(b"SAZ") == 4
            suffix = b"H" if clip == "HardClip" else b"S"
            assert b"SAZa," + str(pos-73).encode() + b",+,74M76" + suffix + b",255,0;" in records
    run("--chimSegmentMin", 12, "--chimOutType", "WithinBAM", "--readFilesIn", "input", ok=False)

    # Repeat the fusion with the actual Krinon backends. Selection alone loses
    # the second segment, and even a wide score range cannot restore window order.
    builder = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else exe.with_name("krinon-build-search-extension")
    subprocess.run([builder, "--genomeDir", "GenomeDir", "--kmer-bases", "5"],
                   cwd=root, check=True, timeout=60)
    # The partner lies outside the normal score range. Both chimeric
    # modes must retain it even with read memoization explicitly off.
    for m in (0, 10):
        run(*common, "--chimMultimapNmax", m, "--readFilesIn", "two.fq", krinon=True, memo="0")
        records = (root / "Chimeric.out.junction").read_text().splitlines()[bool(m):]
        expected = ["b", "818", "-", "a", "819", "-", "0", "0", "0",
                    "two", "819", "118S32M", "701", "118M32S"]
        if m:
            expected += ["1", "150", "116", "144", "144", "0"]
        assert records == ["\t".join(expected)], records

    for memo in (None, "1", "0"):
        for m in (0, 10):
            for score_range in (1, 100):
                log = run(*common, "--chimMultimapNmax", m, "--outFilterMultimapScoreRange", score_range,
                          "--readFilesIn", "input", krinon=True, memo=memo)
                assert b"KRINON_SE_MEMO enabled=1" not in log, log
                check_junctions(m)
        for overlap in (0, 10):
            log = run(*common, "--chimMultimapNmax", 10, "--peOverlapNbasesMin", overlap,
                      "--readFilesIn", "input", "input", krinon=True, memo=memo)
            assert b"KRINON_PE_MEMO enabled=1" not in log, log

    # Ordinary reads still use both caches by default.
    for mode, mates in [(b"SE", ()), (b"PE", ("input",))]:
        log = run("--outSAMtype", "None", "--readFilesIn", "input", *mates, krinon=True)
        assert b"KRINON_" + mode + b"_MEMO enabled=1" in log, log
