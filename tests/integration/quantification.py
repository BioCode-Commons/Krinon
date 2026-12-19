"""GeneCounts and barcode counting share alignments, never molecule identities."""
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

    # The sole exact match to TCAG comes *after* a one-base error.
    # The intronic hit contributes only to GeneFull. N and homopolymer
    # UMIs are excluded but their cDNA reads still contribute to GeneCounts.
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
    run(*args, "--twopassMode", "Basic")
    assert matrix("Gene/raw") == ["1 3 2", "1 1 2", "1 3 2"]
    assert not (root / "_STARpass1" / "Solo.out").exists()
    run(*args, "--soloBarcodeReadLength", 10, ok=False)
    write("barcode.fq", cb[:-1])
    run(*args, ok=False)
