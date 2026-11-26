#!/usr/bin/env python3
"""Build tiny annotated indexes and compare SE stitching on edge-case reads."""

import argparse
from pathlib import Path
import subprocess
import tempfile


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star", type=Path, required=True)
    parser.add_argument("--krinon", type=Path, required=True)
    parser.add_argument("--compare-index", type=Path, required=True)
    parser.add_argument("--star-oracle", type=Path, required=True)
    parser.add_argument("--krinon-trace", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--reads", type=Path, required=True)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    for name in ("star", "krinon", "compare_index", "star_oracle",
                 "krinon_trace", "fasta", "gtf", "reads"):
        setattr(args, name, getattr(args, name).resolve(strict=True))
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix="krinon-stitch-edge-") as temporary:
        root = Path(temporary)
        index = root / "index"
        subprocess.run([
            "python3", str(here / "run_genome_generate_diff.py"),
            "--star", str(args.star), "--krinon", str(args.krinon),
            "--compare-index", str(args.compare_index),
            "--fasta", str(args.fasta), "--gtf", str(args.gtf),
            "--overhang", "16", "--chr-bin-bits", "8", "--prefix-bases", "4",
            "--work-dir", str(index),
        ], cwd=root, check=True)
        comparison = [
            "python3", str(here / "run_stitch_diff.py"),
            "--star-oracle", str(args.star_oracle),
            "--krinon-trace", str(args.krinon_trace),
            "--star-index", str(index / "star"),
            "--krinon-index", str(index / "krinon"),
            "--reads", str(args.reads), "--sample", "511",
        ]
        if args.json:
            comparison.extend(["--json", str(args.json.resolve())])
        subprocess.run(comparison, cwd=root, check=True)


if __name__ == "__main__":
    main()
