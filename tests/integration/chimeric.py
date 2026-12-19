"""Check breakpoint coordinates, per-read barcodes and old/new output modes."""
from pathlib import Path
import random
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)

    def run(*args, ok=True):
        p = subprocess.run([exe, *map(str, args)], cwd=root, capture_output=True, timeout=60)
        assert (p.returncode == 0) == ok, (args, p.stderr)

    rng = random.Random(1234)
    a, b = ("".join(rng.choices("ACGT", k=8000)) for _ in range(2))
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
    for m in [0, 10]:
        extra = ["barcode", "--soloType", "CB_UMI_Simple", "--soloCBwhitelist", "list",
                 "--soloFeatures", "SJ", "--soloCellFilter", "None"] if m else []
        run(*common, "--chimMultimapNmax", m, "--readFilesIn", "input", *extra)
        lines = (root / "Chimeric.out.junction").read_text().splitlines()
        hits = sorted(line.split("\t") for line in lines[bool(m):])
        assert len(hits) == 2, lines
        for i, hit in zip([0, 2], hits):
            assert hit[:7] == ["a", str(pos+1), "+", "b", str(end), "+", "1"], hit
            assert hit[9:14] == [f"q{i}", str(pos-73), "74M76S", str(end+1), "74S76M"], hit
            if m:
                assert hit[-2:] == [cb, umis[i]], hit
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
