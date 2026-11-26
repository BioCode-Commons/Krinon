#!/usr/bin/env python3
"""Build tiny annotated STAR/Krinon indexes and compare edge-case seed traces."""

import argparse
from pathlib import Path
import subprocess
import tempfile


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star", type=Path, required=True)
    parser.add_argument("--krinon", type=Path, required=True)
    parser.add_argument("--star-oracle", type=Path, required=True)
    parser.add_argument("--krinon-trace", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--reads", type=Path, required=True)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    for name in ("star", "krinon", "star_oracle", "krinon_trace",
                 "fasta", "gtf", "reads"):
        setattr(args, name, getattr(args, name).resolve(strict=True))
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix="krinon-seed-edge-") as temporary:
        root = Path(temporary)
        star_index = root/"star-index"
        krinon_index = root/"krinon-index"
        star_index.mkdir()
        subprocess.run([
            str(args.star), "--runMode", "genomeGenerate",
            "--genomeDir", str(star_index),
            "--genomeFastaFiles", str(args.fasta),
            "--sjdbGTFfile", str(args.gtf), "--sjdbOverhang", "16",
            "--genomeChrBinNbits", "8", "--genomeSAindexNbases", "4",
            "--limitGenomeGenerateRAM", "4000000000",
        ], cwd=root, stdout=subprocess.DEVNULL, check=True)
        subprocess.run([
            str(args.krinon), "genomeGenerate",
            "--genomeDir", str(krinon_index),
            "--genomeFastaFiles", str(args.fasta),
            "--sjdbGTFfile", str(args.gtf), "--sjdbOverhang", "16",
            "--genomeChrBinNbits", "8", "--genomeSAindexNbases", "4",
        ], cwd=root, stdout=subprocess.DEVNULL, check=True)
        comparison = [
            "python3", str(here/"run_seed_diff.py"),
            "--star-oracle", str(args.star_oracle),
            "--krinon-trace", str(args.krinon_trace),
            "--star-index", str(star_index),
            "--krinon-index", str(krinon_index),
            "--mate1", str(args.reads), "--sample", "511",
        ]
        if args.json:
            comparison.extend(["--json", str(args.json.resolve())])
        subprocess.run(comparison, cwd=root, check=True)


if __name__ == "__main__":
    main()
