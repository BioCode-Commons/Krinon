"""Check backend selection, optional extension, explicit overrides and paired defaults."""
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

binary, builder = map(Path, sys.argv[1:3])
full = sys.argv[3] == "all"
environment = {k: v for k, v in os.environ.items() if not k.startswith("KRINON_")}


def run(*args, settings=None, success=True):
    p = subprocess.run(args, capture_output=True, text=True, cwd=root, timeout=60,
                       env={**environment, **(settings or {})})
    assert (p.returncode == 0 if success else p.returncode > 0), (args, p.stdout, p.stderr)
    return p.stderr


def rows(path):
    return [line for line in path.read_bytes().splitlines() if not line.startswith(b"@")]


with tempfile.TemporaryDirectory(prefix="krinon-defaults-") as directory:
    root = Path(directory)
    rng = random.Random(301)
    sequence = "".join(rng.choices("ACGT", k=4096))
    (root / "ref.fa").write_text(">test\n" + sequence + "\n")
    for i, bases in enumerate((sequence[100:250], sequence[300:450].translate(
            str.maketrans("ACGT", "TGCA"))[::-1])):
        (root / f"r{i}.fq").write_text(f"@same/{i+1}\n{bases}\n+\n{'I' * 150}\n")

    run(binary, "genomeGenerate", "--genomeDir", "index", "--genomeFastaFiles", "ref.fa",
        "--genomeSAindexNbases", "3", "--genomeChrBinNbits", "8")
    command = (binary, "--genomeDir", "index", "--readFilesIn", "r0.fq")
    star = "mapping_backends seed=star window=star stitch=star"
    krinon = "mapping_backends seed=krinon window=krinon stitch=krinon"
    assert star in run(*command)
    run(builder, "--genomeDir", "index", "--kmer-bases", "5")

    log = run(*command, "--outSAMunmapped", "Within")
    expected = rows(root / "Aligned.out.sam")
    assert expected and krinon in log and "KRINON_SE_MEMO enabled=1" in log, log
    assert "anchor_pair requested=anchor-pair actual=window-score-certificate" in log, log
    if full:
        assert "KRINON_SPLICE_SCAN requested=auto" in log, log
        if sys.platform.startswith("linux"):
            assert "index_mapping requested=anon_huge" in log, log

    log = run(binary, "alignSingleSam", "index", "r0.fq", "single.sam")
    assert krinon in log and rows(root / "single.sam") == expected
    log = run(*command, "--seed-backend", "krinon", "--window-backend", "krinon",
              "--stitch-backend", "krinon", "--outSAMunmapped", "Within",
              settings={"KRINON_SE_MEMO": "0", "KRINON_SE_CANDIDATE": "legacy",
                        "KRINON_INDEX_ANON_HUGE": "0", "KRINON_SPLICE_SCAN": "scalar"})
    assert krinon in log and "KRINON_SE_MEMO enabled=1" not in log and "anchor_pair" not in log
    assert "index_mapping requested=anon_huge" not in log
    assert not full or "KRINON_SPLICE_SCAN requested=scalar actual=scalar" in log
    assert rows(root / "Aligned.out.sam") == expected
    assert star in run(*command, "r1.fq")
    assert star in run(*command, "--seed-backend", "star")
    assert "seed=star window=krinon stitch=star" in run(*command, "--window-backend", "krinon")
    (root / "index" / "krinon-search.ext").write_bytes(b"invalid")
    run(*command, success=False)
    assert star in run(binary, "alignSingleSam", "index", "r0.fq", "star.sam",
                       "--seed-backend", "star")
