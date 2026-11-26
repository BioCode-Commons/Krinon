#!/usr/bin/env python3
"""Run the module/IO/thread matrix against STAR and an unchanged product binary.

On the migrated product, mmap and buffered exercise compatibility aliases for
the same pread backend. Comparisons ignore cross-read output order.
"""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

from compare_primary import compare
from benchmark_se_sam import numeric_statistics
from compare_sam import compare_ordered_sam, compare_unordered_sam


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def execute(command, prefix):
    with Path(str(prefix) + "stdout").open("w") as out, Path(str(prefix) + "stderr").open("w") as err:
        subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(prefix) + "time", *command],
                       stdout=out, stderr=err, check=True)
    wall, rss = Path(str(prefix) + "time").read_text().split()
    return {"command": command, "wall_seconds": float(wall), "peak_rss_kib": int(rss)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("star", "baseline", "krinon", "star-index", "krinon-index", "reads", "mate2", "work-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 8])
    parser.add_argument("--stitch-backends", choices=["star", "krinon"], nargs="+", default=["star", "krinon"])
    parser.add_argument("--repeats", type=int, default=1)
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    report = {"binaries": {name: {"path": str(getattr(args, name).resolve()),
                                  "sha256": digest(getattr(args, name))}
                           for name in ("star", "baseline", "krinon")},
              "inputs": {"reads": str(args.reads.resolve()), "mate2": str(args.mate2.resolve())},
              "rows": []}
    report_path = args.work_dir / "report.json"

    def command(binary, index, reads, prefix, threads):
        return [str(binary.resolve()), "--genomeDir", str(index.resolve()), "--readFilesIn", *reads,
                "--runThreadN", str(threads), "--outFileNamePrefix", str(prefix.resolve()),
                "--outSAMtype", "SAM", "--outSAMunmapped", "Within", "--outSAMorder", "Paired"]

    for layout in ("se", "pe"):
        reads = [str(args.reads.resolve())] + ([str(args.mate2.resolve())] if layout == "pe" else [])
        star_prefix = args.work_dir / f"{layout}-star."
        star_run = execute(command(args.star, args.star_index, reads, star_prefix, 1), star_prefix)
        baseline_prefix = args.work_dir / f"{layout}-baseline."
        baseline_run = execute(command(args.baseline, args.krinon_index, reads, baseline_prefix, 1), baseline_prefix)
        star_sam = Path(str(star_prefix) + "Aligned.out.sam")
        baseline_sam = Path(str(baseline_prefix) + "Aligned.out.sam")
        report[layout + "_baseline"] = {"star": star_run, "baseline": baseline_run,
            "comparison": compare(star_sam, baseline_sam, unordered=True)}
        for repeat in range(args.repeats):
            combinations = list(itertools.product(("star", "krinon"), ("star", "krinon"),
                args.stitch_backends, args.threads, ("mmap", "buffered")))
            if repeat % 2:
                combinations.reverse()
            for seed, window, stitch, threads, io in combinations:
                name = f"{layout}-{seed}-{window}-{stitch}-{threads}-{io}-{repeat}"
                prefix = args.work_dir / (name + ".")
                cmd = command(args.krinon, args.krinon_index, reads, prefix, threads)
                cmd.extend(["--seed-backend", seed, "--window-backend", window, "--stitch-backend", stitch,
                            "--io-backend", io, "--profile-runtime"])
                row = {"name": name, "layout": layout, "seed": seed, "window": window, "stitch": stitch,
                       "threads": threads, "io": io, "repeat": repeat, **execute(cmd, prefix)}
                row["comparison"] = compare(star_sam, Path(str(prefix) + "Aligned.out.sam"), unordered=True)
                try:
                    row["exact_sam_records"] = compare_unordered_sam(star_sam, Path(str(prefix) + "Aligned.out.sam"))
                    row["exact_sam_equal"] = True
                except AssertionError as error:
                    row["exact_sam_equal"] = False
                    row["exact_sam_error"] = str(error)
                row["sj_equal"] = Path(str(star_prefix) + "SJ.out.tab").read_bytes() == Path(str(prefix) + "SJ.out.tab").read_bytes()
                original_stats = numeric_statistics(Path(str(star_prefix) + "Log.final.out"))
                actual_stats = numeric_statistics(Path(str(prefix) + "Log.final.out"))
                row["statistics_differences"] = {key: [original_stats.get(key), actual_stats.get(key)]
                    for key in original_stats.keys() | actual_stats.keys() if original_stats.get(key) != actual_stats.get(key)}
                report["rows"].append(row)
                report_path.write_text(json.dumps(report, indent=2) + "\n")
                print(name, row["comparison"]["primary_different_groups"], "primary differences", flush=True)
    return 0 if all(row["comparison"]["primary_equal"] for row in report["rows"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
