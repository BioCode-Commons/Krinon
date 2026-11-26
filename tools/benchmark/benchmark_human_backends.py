#!/usr/bin/env python3
"""Measure STAR, the unchanged product, and selected Krinon modules sequentially.

Supply the first ten million mate records as uncompressed FASTQs. Timed runs
finish before differential comparisons begin. Keep other benchmark jobs idle.
The default Krinon stitch selection requires an implemented, approved DP backend.
"""

import argparse
from collections import defaultdict
from datetime import datetime
import json
from pathlib import Path
import re
import statistics

from benchmark_backend_matrix import digest, execute
from benchmark_se_sam import numeric_statistics
from compare_primary import compare
from compare_sam import compare_unordered_sam


def runtime_metrics(prefix):
    text = Path(str(prefix) + "stderr").read_text()
    result = {}
    if match := re.search(r"initialization_seconds reference=([^\n]+)", text):
        parts = dict(re.findall(r"(reference|index|seed_bind|pipeline_setup)=([\d.eE+-]+)", "reference=" + match[1]))
        result.update({name + "_seconds": float(value) for name, value in parts.items()})
        result["initialization_seconds"] = sum(float(value) for value in parts.values())
    for name, pattern in (
        ("initialization_seconds", r"initialization_seconds total=([\d.eE+-]+)"),
        ("mapping_wall_seconds", r"mapping_wall_seconds=([\d.eE+-]+)"),
    ):
        if match := re.search(pattern, text):
            result[name] = float(match[1])
    events = {}
    for line in Path(str(prefix) + "stdout").read_text().splitlines():
        if match := re.match(r"([A-Z][a-z]{2} \d\d \d\d:\d\d:\d\d) .*?(loading genome|started mapping|finished mapping)$", line):
            events[match[2]] = datetime.strptime("2000 " + match[1], "%Y %b %d %H:%M:%S")
    for name, first, last in (("star_log_load_seconds", "loading genome", "started mapping"),
                              ("star_log_mapping_seconds", "started mapping", "finished mapping")):
        if first in events and last in events:
            result[name] = (events[last] - events[first]).total_seconds()
    return result


def compare_outputs(reference, actual):
    left = Path(str(reference) + "Aligned.out.sam")
    right = Path(str(actual) + "Aligned.out.sam")
    result = compare(left, right, unordered=True)
    try:
        result["exact_sam_records"] = compare_unordered_sam(left, right)
        result["exact_sam_equal"] = True
    except AssertionError as error:
        result["exact_sam_equal"] = False
        result["exact_sam_error"] = str(error)
    result["sj_equal"] = Path(str(reference) + "SJ.out.tab").read_bytes() == Path(str(actual) + "SJ.out.tab").read_bytes()
    a = numeric_statistics(Path(str(reference) + "Log.final.out"))
    b = numeric_statistics(Path(str(actual) + "Log.final.out"))
    result["statistics_differences"] = {key: [a.get(key), b.get(key)]
        for key in a.keys() | b.keys() if a.get(key) != b.get(key)}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("star", "baseline", "krinon", "star-index", "krinon-index", "reads", "mate2", "work-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 32])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--krinon-stitch-backend", choices=["star", "krinon"], default="krinon")
    parser.add_argument("--io-backend", choices=["pread", "mmap", "buffered"], default="mmap")
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.work_dir / "report.json"
    report = {"complete_krinon_backend": args.krinon_stitch_backend == "krinon", "requested_repeats": args.repeats,
        "stage_timing_scope": "Native initialization and mapping wall time only; fine-grained stage profiles require separate runs.",
        "binaries": {name: {"path": str(getattr(args, name).resolve()), "sha256": digest(getattr(args, name))}
                     for name in ("star", "baseline", "krinon")},
        "inputs": {name: {"path": str(getattr(args, name).resolve()), "bytes": getattr(args, name).stat().st_size}
                   for name in ("reads", "mate2")},
        "indices": {}, "rows": []}
    for name in ("star_index", "krinon_index"):
        directory = getattr(args, name)
        report["indices"][name] = {"path": str(directory.resolve()),
            "files": {path.name: path.stat().st_size for path in sorted(directory.iterdir()) if path.is_file()}}

    def save():
        report_path.write_text(json.dumps(report, indent=2) + "\n")

    save()
    for layout in ("se", "pe"):
        reads = [str(args.reads.resolve())] + ([str(args.mate2.resolve())] if layout == "pe" else [])
        for threads in args.threads:
            for repeat in range(args.repeats):
                order = ("star", "baseline", "krinon") if repeat % 2 == 0 else ("krinon", "baseline", "star")
                for backend in order:
                    prefix = args.work_dir / f"{layout}-{threads}-{repeat}-{backend}."
                    binary = getattr(args, backend)
                    index = args.star_index if backend == "star" else args.krinon_index
                    command = [str(binary.resolve()), "--genomeDir", str(index.resolve()), "--readFilesIn", *reads,
                        "--runThreadN", str(threads), "--outSAMtype", "SAM", "--outSAMunmapped", "Within",
                        "--outSAMorder", "Paired", "--outFileNamePrefix", str(prefix.resolve())]
                    if backend != "star":
                        command.extend(["--io-backend", args.io_backend, "--profile-runtime"])
                    if backend == "krinon":
                        command.extend(["--seed-backend", "krinon", "--window-backend", "krinon",
                                        "--stitch-backend", args.krinon_stitch_backend])
                    row = {"layout": layout, "threads": threads, "repeat": repeat, "backend": backend,
                           "prefix": str(prefix.resolve()), **execute(command, prefix), **runtime_metrics(prefix)}
                    report["rows"].append(row)
                    save()
                    print(layout, threads, repeat, backend, row["wall_seconds"], "seconds", flush=True)

    groups = defaultdict(list)
    for row in report["rows"]:
        groups[(row["layout"], row["threads"], row["backend"])].append(row)
    report["medians"] = []
    for (layout, threads, backend), rows in groups.items():
        report["medians"].append({"layout": layout, "threads": threads, "backend": backend, "measurements": len(rows),
            **{metric: statistics.median(row[metric] for row in rows)
               for metric in ("wall_seconds", "peak_rss_kib", "initialization_seconds", "mapping_wall_seconds")
               if all(metric in row for row in rows)},
            "max_peak_rss_kib": max(row["peak_rss_kib"] for row in rows)})
    save()
    for row in report["rows"]:
        reference = groups[(row["layout"], args.threads[0], "star")][0]["prefix"]
        row["comparison"] = compare_outputs(reference, row["prefix"])
        save()
        print(row["prefix"], row["comparison"]["primary_different_groups"], "primary differences", flush=True)
    return 0 if all(row["comparison"]["primary_equal"] for row in report["rows"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
