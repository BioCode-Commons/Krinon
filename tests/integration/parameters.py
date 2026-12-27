"""Check parameter precedence, stdout streams and chain boundaries."""
import gzip
from pathlib import Path
import random
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)

    def run(*args, ok=True):
        p = subprocess.run([exe, *args], cwd=root, capture_output=True, timeout=45)
        assert (p.returncode == 0) == ok, (args, p.stderr)
        return p.stdout

    genome = "".join(random.Random(37).choices("GCTA", k=9000))
    (root / "genome.fa").write_text(">chr1\n" + genome + "\n")
    run("--runMode=genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", "4", "--genomeChrBinNbits", "9")
    subprocess.run([exe.with_name("krinon-build-search-extension"), "--genomeDir", "GenomeDir",
                    "--kmer-bases", "5"], cwd=root, check=True, capture_output=True, timeout=60)
    (root / "one read.fq").write_text("@r\n" + genome[123:223] + "\n+\n" + "I"*100 + "\n")
    (root / "first").write_text('# comment\n// another\nreadFilesIn "one read.fq"\n'
                                'runThreadN 0\noutSAMtype None\nrunRNGseed 123\n')
    (root / "second").write_text("outSAMtype SAM\noutSAMorder PairedKeepInputOrder\n")
    args = ["--runThreadN=3", "--parametersFiles", "first", "second", "--outStd=SAM"]
    result = run(*args)
    assert b"\nr\t0\tchr1\t124\t255\t100M\t" in result
    assert not (root / "Aligned.out.sam").exists()
    assert (root / "Log.final.out").is_file()
    files=[root/"GenomeDir"/f for f in ("reference.bin","index.sa")]
    before=[p.read_bytes() for p in files]
    run("--genomeLoad","LoadAndExit")
    # A sparse index exercises parallel reads and the final short block while preserving the tiny
    # alignment fixture.
    large = root/"preload"
    large.mkdir()
    for name,size in (("reference.bin", 65*1024*1024+17), ("index.sa", 4097)):
        with (large/name).open("wb") as f:
            f.seek(size-1)
            f.write(b"X")
    run("--genomeLoad","LoadAndExit","--genomeDir",str(large),"--runThreadN","4",
        "--seed-backend","star")
    assert (large/"reference.bin").stat().st_size == 65*1024*1024+17
    assert (large/"index.sa").read_bytes()[-1:] == b"X"
    for mode in ("LoadAndKeep","LoadAndRemove","NoSharedMemory"):
        out=run(*args,"--genomeLoad",mode,"--genomeType","Full")
        assert out.splitlines()[-1]==result.splitlines()[-1]
    run("--genomeLoad","Remove")
    assert before==[p.read_bytes() for p in files]
    run("--genomeLoad","Bad",ok=False)
    run("--genomeLoad","LoadAndExit","--genomeDir","missing",ok=False)
    import os
    import stat
    old = os.umask(0o027)
    try:
        for mode, expected in [("User_RWX", 0o700), ("All_RWX", 0o750)]:
            direct = run(*args, "--runDirPerm", mode, "--outFileNamePrefix", f"{mode}/output/",
                         "--readFilesCommand", "cat", "--sysShell", "/bin/sh")
            assert b"\nr\t0\tchr1\t124\t255\t100M\t" in direct
            assert stat.S_IMODE((root / mode / "output").stat().st_mode) == expected
    finally:
        os.umask(old)
    run(*args, "--runDirPerm", "invalid", ok=False)
    run(*args, "--readFilesCommand", "cat", "--sysShell", "missing-shell", ok=False)
    unusual = "literal $(touch BAD).fq"
    (root / unusual).write_bytes((root / "one read.fq").read_bytes())
    run("--readFilesIn", unusual, "--sysShell", "/bin/sh", "--readFilesCommand", "cat",
        "--outSAMtype", "None")
    assert not (root / "BAD").exists()
    for mode in ["Unsorted", "SortedByCoordinate"]:
        dest = "out" if mode == "Unsorted" else "sortedByCoord.out"
        data = run("--parametersFiles=first", "--outStd=BAM_"+mode,
                   "--runThreadN", "2", "--outSAMtype", "BAM", mode)
        assert gzip.decompress(data).startswith(b"BAM\1")
        assert not (root / f"Aligned.{dest}.bam").exists()
    run("--parametersFiles", "missing", ok=False)
    for contents in ["runThreadN 2\nrunThreadN 3", 'readFilesIn "unclosed', "parametersFiles first",
                     "outFileNamePrefix another", "--runThreadN 3", "runThreadN"]:
        (root / "bad").write_text(contents+"\n")
        run("--parametersFiles", "bad", ok=False)
    run("--readFilesIn", "one read.fq", "--outStd", "BAM_Unsorted", ok=False)

    (root / "test.chain").write_text("chain 100 old 200 + 10 60 new 400 + 100 155 1\n"
                                     "20 10 15\n20\n")
    attrs = '\t.\t-\t.\tgene_id "gene X";\n'
    rows = [f"old\tsrc\texon\t{x}\t{y}" + attrs for x, y in [(1, 28), (25, 37), (30, 39), (34, 70)]]
    (root / "in.gtf").write_text("# header\n" + "".join(rows))
    run("--runMode=liftOver", "--sjdbGTFfile", "in.gtf", "--genomeChainFiles", "test.chain")
    expected = [f"new\tsrc\texon\t{x}\t{y}" + attrs for x, y in [(100, 118), (115, 119), (135, 154)]]
    assert (root / "GTFliftOver_1.gtf").read_text() == "".join(expected)
    assert (root / "GTFliftOver_1.gtf.unlifted").read_text() == rows[2]

    # An option expecting a value must preserve the next flag for its own parser, even across
    # option groups.
    for flag in ("--quantMode", "--twopassMode", "--outFileNamePrefix", "--readMatesLengthsIn"):
        failed = subprocess.run([exe, flag, "--outStd", "Log"], cwd=root, capture_output=True)
        assert failed.returncode == 2
        assert failed.stderr == f"alignReads: missing value for {flag}\n".encode(), failed.stderr

    # Flush long attributes while preserving trailing whitespace in column 5.
    tail = "\t.\t+\t.\t" + "a" * 4096 + "\n"
    (root / "in.gtf").write_text(("\told  src exon 10 29" + tail) * 160)
    run("--runMode", "liftOver", "--sjdbGTFfile", "in.gtf", "--genomeChainFiles", "test.chain")
    assert (root / "GTFliftOver_1.gtf").read_text() == ("new\tsrc\texon\t100\t119" + tail) * 160
