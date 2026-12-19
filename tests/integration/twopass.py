"""A novel splice junction must become searchable on the second pass."""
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

    g = "".join(random.Random(41).choices("ACGT", k=12000))
    g = g[:2000] + "GT" + g[2002:5998] + "AG" + g[6000:]
    (root / "genome.fa").write_text(">chr1\n" + g + "\n")
    run("--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", 5, "--genomeChrBinNbits", 10)
    index = root / "GenomeDir"
    original = {f.name: f.read_bytes() for f in index.iterdir() if f.is_file()}
    reads = [g[2000-n:2000]+g[6000:6100-n] for n in [50, 47, 45, 41, 3]]
    reads.append(reads[-1].translate(str.maketrans("ACGT", "TGCA"))[::-1])
    (root / "reads.fq").write_text("".join(f"@q{i}\n{s}\n+\n{'I'*len(s)}\n" for i,s in enumerate(reads)))
    args = ["--readFilesIn", "reads.fq", "--outSAMunmapped", "Within", "--runThreadN", 3,
            "--outSAMorder", "PairedKeepInputOrder"]
    def align(prefix, *extra):
        run(*args, "--outFileNamePrefix", prefix, *extra)
        return [row for row in (root / (prefix+"Aligned.out.sam")).read_text().splitlines()
                if not row.startswith("@")]

    plain = align("a.")
    two = align("b.", "--twopassMode", "Basic", "--twopass1readsN", 4,
                "--sjdbOverhang", 99, "--sjdbInsertSave", "All")
    assert len(two) == 6
    pass1 = root / "b._STARpass1"
    assert not list(pass1.glob("Aligned*"))
    assert (pass1 / "SJ.out.tab").read_text().split()[:7] == ["chr1","2001","6000","1","1","0","4"]
    assert (root / "b.SJ.out.tab").read_text().split()[:7] == ["chr1","2001","6000","1","1","1","6"]
    assert all("3M4000N97M" in row for row in two[-2:])
    assert all("3M4000N97M" not in row for row in plain[-2:])
    assert two == align("c.", "--genomeDir", "b._STARgenome")
    assert two == align("d.", "--sjdbFileChrStartEnd", pass1 / "SJ.out.tab", "--sjdbOverhang", 99)
    (root / "empty-junctions.fq").write_text("@r\n" + g[100:200] + "\n+\n" + "I"*100 + "\n")
    assert align("e.", "--twopassMode", "Basic", "--readFilesIn", "empty-junctions.fq") == \
        align("f.", "--readFilesIn", "empty-junctions.fq")
    run("--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", 5, "--genomeChrBinNbits", 10, "--genomeDir", "rebuild",
        "--sjdbOverhang", 99, "--sjdbFileChrStartEnd", pass1 / "SJ.out.tab")
    assert two == align("g.", "--genomeDir", "rebuild")
    for file in ("reference.bin", "index.sa", "sjdbInfo.txt", "sjdbList.out.tab"):
        assert (root / "rebuild" / file).read_bytes() == (root / "b._STARgenome" / file).read_bytes(), file
    assert original == {f.name: f.read_bytes() for f in index.iterdir() if f.is_file()}
    run(*args, "--twopass1readsN", 3, ok=False)
    run(*args, "--twopassMode", "Basic", "--twopass1readsN", 0, ok=False)
    run(*args, "--sjdbFileChrStartEnd", "missing.tab", ok=False)
