"""Verify BAM output with the local record decoder."""
from collections import Counter
import gzip
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile


def decode(path):
    with path.open("rb") as f:
        f.seek(-28, 2)
        assert f.read() == bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    data = gzip.decompress(path.read_bytes())
    assert data.startswith(b"BAM\1")
    i = 8 + struct.unpack_from("<I", data, 4)[0]
    header = data[8:i].decode().splitlines()
    n, = struct.unpack_from("<I", data, i)
    i += 4
    refs = []
    for _ in range(n):
        size, = struct.unpack_from("<I", data, i)
        i += 4
        refs.append((data[i:i+size], struct.unpack_from("<I", data, i+size)[0]))
        i += size + 4
    assert refs == [(b"chr1\0", 4000)]
    rows = []
    while i < len(data):
        size, tid, pos, name_size = struct.unpack_from("<IIIB", data, i)
        end = i + size + 4
        name = data[i+36:i+35+name_size].decode()
        rows.append(((tid, pos, int(name[1:])), data[i:end]))
        i = end
    assert i == len(data)
    return header[0], rows


exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    rng = random.Random(7)
    g = "".join(rng.choices("ACGT", k=4000))
    (root / "genome.fa").write_text(">chr1\n" + g + "\n")
    subprocess.run([exe, "--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
                    "--genomeSAindexNbases", "4", "--genomeChrBinNbits", "8"],
                   cwd=root, check=True, timeout=60)
    count = 6200
    fq = root / "input.fq"
    with fq.open("w") as f:
        for i in range(count):
            # Equal coordinate runs, out of order positions and unmapped reads.
            start = 100 if i % 2 else 1500 - i % 1000
            seq = g[start:start+101] if i % 5 else "N"*101
            f.write(f"@r{i}\n{seq}\n+\n{'I'*101}\n")

    def run(prefix, *options, ok=True):
        args = [exe, "--seed-backend", "star", "--window-backend", "star", "--stitch-backend", "star",
                "--readFilesIn", "input.fq,input.fq", "--readMapNumber", str(count+3),
                "--outFileNamePrefix", prefix, "--runThreadN", "6", "--outSAMunmapped", "Within"]
        p = subprocess.run(args+list(options), cwd=root, timeout=60, capture_output=True)
        assert (p.returncode == 0) == ok, p.stderr

    run("ordered.", "--outSAMorder", "PairedKeepInputOrder", "--outSAMmode", "NoQS")
    sam = [row.split("\t") for row in (root / "ordered.Aligned.out.sam").read_text().splitlines()
           if not row.startswith("@")]
    assert [r[0] for r in sam] == [f"r{i%count}" for i in range(count+3)]
    assert all(r[10] == "*" for r in sam)
    # Keep one complete fragment in the output buffer and cross file boundaries.
    limits=["--limitIObufferSize","2048","1024","--limitOutSAMoneReadBytes","1024"]
    run("bounded.","--outSAMorder","PairedKeepInputOrder","--outSAMmode","NoQS",*limits)
    assert sam==[line.split("\t") for line in (root/"bounded.Aligned.out.sam").read_text().splitlines()
                 if not line.startswith("@")]
    run("bad.","--limitIObufferSize","128","1024",ok=False)
    run("bad.","--limitIObufferSize","8192",ok=False)
    run("bad.","--limitOutSAMoneReadBytes","32",ok=False)
    run("bad.","--outSAMtype","BAM","Unsorted","--limitOutSAMoneReadBytes","32",ok=False)
    run("bad.","--readMatesLengthsIn","unknown",ok=False)
    run("off.", "--outSAMtype", "None")
    assert not list(root.glob("off.Aligned*"))
    assert (root / "off.SJ.out.tab").read_bytes() == (root / "ordered.SJ.out.tab").read_bytes()
    # Zero-based vG coordinates, one-based genotype indices, and automatic
    # vW output. A second locus with eleven variants must take the short path.
    loci = [150, *range(601, 612)]
    with (root / "test.vcf").open("w") as f:
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for pos in reversed(loci):
            alt = "C" if g[pos] == "A" else "A"
            f.write(f"chr1\t{pos+1}\t.\t{g[pos]}\t{alt}\t.\tPASS\t.\tGT\t0/1\n")
    run("var.", "--outSAMtype", "BAM", "Unsorted", "--varVCFfile", "test.vcf",
        "--waspOutputMode", "SAMtag", "--outSAMattributes", "vG", "vA")
    _, variants = decode(root / "var.Aligned.out.bam")
    mapped = {key[2]: data for key, data in variants if key[0] == 0}
    assert b"vGBi" + struct.pack("<II", 1, 150) + b"vABc" + struct.pack("<IB", 1, 1) in mapped[1]
    assert b"vW" + b"i" + struct.pack("<i", 1) in mapped[1] or b"vWC\x01" in mapped[1]
    assert b"vW" + b"i" + struct.pack("<i", 7) in mapped[902] or b"vWC\x07" in mapped[902]
    run("badvar.", "--outSAMtype", "BAM", "Unsorted", "--outSAMattributes", "vA", ok=False)
    run("badwasp.", "--varVCFfile", "test.vcf", "--waspOutputMode", "SAMtag", ok=False)
    scratch = root / "scratch"
    scratch.mkdir()
    sentinel = scratch / "keep"
    sentinel.touch()
    run("both.", "--outSAMtype", "BAM", "Unsorted", "SortedByCoordinate",
        "--outTmpDir", "scratch", "--limitBAMsortRAM", "8192", "--outBAMcompression", "0")
    assert list(scratch.iterdir()) == [sentinel]
    assert not (root / "both.Aligned.out.sam").exists()
    h, ordered = decode(root / "both.Aligned.sortedByCoord.out.bam")
    plain_h, plain = decode(root / "both.Aligned.out.bam")
    assert "SO:coordinate" in h and "SO:coordinate" not in plain_h
    assert len(plain) == count + 3 and Counter(plain) == Counter(ordered)
    # Names repeat in the second input file. Compare stable input ordinals.
    keys = [(0, int(row[3])-1, i) if row[2] != "*" else (0xffffffff, 0xffffffff, i)
            for i, row in enumerate(sam)]
    assert [k for k, _ in ordered] == [(tid, pos, i%count) for tid, pos, i in sorted(keys)]
    run("profile.", "--outSAMtype", "BAM", "SortedByCoordinate", "--profile-stages",
        "--outBAMcompression", "9", "--outBAMsortingThreadN", "2")
    assert decode(root / "profile.Aligned.sortedByCoord.out.bam") == (h, ordered)
    run("tiny.", "--outSAMtype", "BAM", "SortedByCoordinate", "--outTmpDir", "scratch",
        "--limitBAMsortRAM", "1", ok=False)
    assert list(scratch.iterdir()) == [sentinel]
    for args in (["--outBAMcompression", "10"], ["--outBAMsortingBinsN", "0"],
                 ["--outSAMorder", "PairedKeepInputOrder"], ["--limitBAMsortRAM", "-5"]):
        run("bad.", "--outSAMtype", "BAM", "Unsorted", *args, ok=False)

    run("save.", "--outSAMtype", "BAM", "SortedByCoordinate", "--outTmpDir", "scratch",
        "--limitBAMsortRAM", "8192", "--outTmpKeep", "All")
    private, = scratch.glob("krinon-sort-*")
    assert any(private.glob("*.bgzf")) and sentinel.is_file()
    assert decode(root / "save.Aligned.sortedByCoord.out.bam")[1] == decode(
        root / "both.Aligned.sortedByCoord.out.bam")[1]
    run("bad.", "--outTmpKeep", "invalid", ok=False)
