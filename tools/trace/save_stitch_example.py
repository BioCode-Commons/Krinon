#!/usr/bin/env python3
"""Save a readable, complete 1000-read STAR/Krinon SE stitching example."""

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import tempfile

import sys

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "tests/integration"))

from run_stitch_diff import compare, run, sample_fastq


WINDOW_TYPES = ("STITCH_READ\t", "STITCH_WIN\t", "STITCH_WA\t")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def split_oracle_trace(source: Path, windows: Path, candidates: Path) -> None:
    with source.open() as inp, windows.open("w") as win, candidates.open("w") as out:
        for line in inp:
            if line.startswith(WINDOW_TYPES):
                win.write(line)
            elif line.startswith(("STITCH_OUT\t", "STITCH_TR\t", "STITCH_META\t",
                                  "STITCH_EXON\t", "STITCH_JUNCTION\t", "STITCH_BEST\t")):
                out.write(line)


def save_summary(reads: Path, trace: Path, star_index: Path,
                 destination: Path, chromosomes: Path) -> None:
    names = (star_index / "chrName.txt").read_text().splitlines()
    starts = [int(x) for x in (star_index / "chrStart.txt").read_text().splitlines()]
    lengths = [int(x) for x in (star_index / "chrLength.txt").read_text().splitlines()]
    if len(names) != len(lengths) or len(starts) < len(names):
        raise ValueError("STAR chromosome tables have incompatible lengths")
    with chromosomes.open("w") as out:
        out.write("chromosome_id\tname\tglobal_start_0based\tlength\n")
        for i, (name, start, length) in enumerate(zip(names, starts, lengths)):
            out.write(f"{i}\t{name}\t{start}\t{length}\n")
    best = {}
    candidate_counts = Counter()
    window_counts = Counter()
    with trace.open() as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "STITCH_OUT":
                window_counts[fields[1]] += 1
            elif fields[0] == "STITCH_TR":
                candidate_counts[fields[1]] += 1
            elif fields[0] == "STITCH_BEST":
                best[fields[1]] = fields[2:]
    with reads.open() as inp, destination.open("w") as out:
        out.write("read\tbest_score\tchromosome\tposition_1based\tstrand"
                  "\tglobal_start_0based\tgenome_span\taccepted_windows"
                  "\tvisited_windows\tcandidates\n")
        for header in inp:
            name = header.rstrip("\n").split()[0]
            for _ in range(3):
                if not inp.readline():
                    raise ValueError("truncated FASTQ")
            if name not in best:
                raise ValueError(f"missing STITCH_BEST for {name}")
            score, global_start, genome_span, chromosome_id, strand, accepted = best[name]
            chromosome = int(chromosome_id)
            if accepted == "0":
                chromosome_name, position, strand_name = "*", "0", "*"
            else:
                chromosome_name = names[chromosome]
                position = str(int(global_start) - starts[chromosome] + 1)
                strand_name = "+" if strand == "0" else "-"
            out.write("\t".join([name, score, chromosome_name, position,
                                  strand_name, global_start, genome_span,
                                  accepted, str(window_counts[name]),
                                  str(candidate_counts[name])]) + "\n")


def verify_sam_reads(reads: Path, sam: Path) -> int:
    with reads.open() as inp:
        read_names = {line.split()[0][1:] for index, line in enumerate(inp)
                      if index % 4 == 0}
    sam_names = set()
    records = 0
    with sam.open() as inp:
        for line in inp:
            if not line.startswith("@"):
                sam_names.add(line.split("\t", 1)[0])
                records += 1
    if read_names != sam_names:
        raise ValueError(f"STAR SAM read names differ: missing={len(read_names - sam_names)}, "
                         f"extra={len(sam_names - read_names)}")
    return records


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star", type=Path, required=True,
                        help="Unmodified STAR executable in this project")
    parser.add_argument("--star-oracle", type=Path, required=True)
    parser.add_argument("--krinon-trace", type=Path, required=True)
    parser.add_argument("--star-index", type=Path, required=True)
    parser.add_argument("--krinon-index", type=Path, required=True)
    parser.add_argument("--reads", type=Path, required=True)
    parser.add_argument("--count", type=int, default=1000)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.count < 1:
        parser.error("--count must be positive")
    for name in ("star", "star_oracle", "krinon_trace", "star_index", "krinon_index", "reads"):
        setattr(args, name, getattr(args, name).resolve(strict=True))
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    sampled = output / "reads.fastq"
    sample_fastq(args.reads, sampled, args.count)

    with tempfile.TemporaryDirectory(prefix="krinon-stitch-example-") as temporary:
        raw = Path(temporary) / "oracle.stderr"
        oracle_wall = run([
            str(args.star_oracle), "--runMode", "alignReads", "--runThreadN", "1",
            "--genomeDir", str(args.star_index), "--readFilesIn", str(sampled),
            "--outFileNamePrefix", str(output / "trace."), "--outSAMtype", "None",
        ], output, output / "trace.stdout", raw,
            dict(os.environ, STAR_STITCH_TRACE="1"))
        krinon = output / "krinon.stitch.tsv"
        krinon_wall = run([
            str(args.krinon_trace), str(args.krinon_index), str(sampled),
            str(raw), str(krinon),
        ], output, output / "krinon.stdout", output / "krinon.stderr")
        windows, candidates, exons, star_seconds, krinon_seconds = compare(raw, krinon)
        split_oracle_trace(raw, output / "star.windows.tsv", output / "star.stitch.tsv")

    baseline_wall = run([
        str(args.star), "--runMode", "alignReads", "--runThreadN", "1",
        "--genomeDir", str(args.star_index), "--readFilesIn", str(sampled),
        "--outFileNamePrefix", str(output / "star."), "--outSAMtype", "SAM",
        "--outSAMunmapped", "Within",
    ], output, output / "star.stdout", output / "star.stderr")
    sam = output / "star.Aligned.out.sam"
    if not sam.is_file():
        raise RuntimeError("STAR did not write star.Aligned.out.sam")
    sam_records = verify_sam_reads(sampled, sam)
    save_summary(sampled, output / "krinon.stitch.tsv", args.star_index,
                 output / "summary.tsv", output / "chromosomes.tsv")
    (output / "FORMAT.md").write_text(
        (PROJECT_ROOT / "docs/stitch_trace_format.md").read_text())

    files = ("reads.fastq", "star.windows.tsv", "star.stitch.tsv",
             "krinon.stitch.tsv", "star.Aligned.out.sam", "summary.tsv",
             "chromosomes.tsv", "FORMAT.md")
    manifest = {
        "sample_reads": args.count,
        "star_source_executable": str(args.star),
        "star_oracle_executable": str(args.star_oracle),
        "krinon_trace_executable": str(args.krinon_trace),
        "source_fastq": str(args.reads),
        "star_index": str(args.star_index),
        "krinon_index": str(args.krinon_index),
        "windows": windows,
        "candidates": candidates,
        "exons": exons,
        "star_sam_records": sam_records,
        "exact_stitch_match_excluding_elapsed_ns": True,
        "star_stitch_seconds": star_seconds,
        "krinon_stitch_seconds": krinon_seconds,
        "oracle_wall_seconds": oracle_wall,
        "krinon_trace_wall_seconds": krinon_wall,
        "star_baseline_wall_seconds": baseline_wall,
        "sha256": {name: sha256(output / name) for name in files},
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (output / "README.md").write_text(
        f"# {args.count} 条单端 read 的完整 Stitching 阶段输出\n\n"
        "`reads.fastq` 是输入；`star.windows.tsv` 是测试用 STAR 在运行时输出的有序窗口与 seed，"
        "也是 Krinon 阶段的实际输入。`star.stitch.tsv` 和 `krinon.stitch.tsv` 分别保存**全部**"
        "窗口候选、内部指标、exon、junction 和每条 read 的最佳候选，按相同顺序排列。"
        "两文件除 `STITCH_OUT` 最后一列的纳秒耗时外，已逐行逐字段核对一致。\n\n"
        "`summary.tsv` 每条 read 一行，给出最佳分数、染色体、染色体内 1-based 位置、"
        "方向、窗口和候选数；`chromosomes.tsv` 提供数字染色体 ID、名称与全局起点对照。"
        "`manifest.json` 记录数量、路径和 SHA-256。数字染色体 ID 对应 STAR 索引的染色体顺序，"
        "genome_start 是拼接参考的全局坐标。`STITCH_TR` 之后依次有同一候选的"
        "`STITCH_META`、`STITCH_EXON` 和可能的 `STITCH_JUNCTION`。所有列的说明见 `FORMAT.md`。\n\n"
        f"`star.Aligned.out.sam` 是**项目目录原版 STAR** 对同一批 read 的 SAM，"
        f"包含 {sam_records:,} 条记录，覆盖全部 {args.count:,} 个输入 read；"
        "设置 `--outSAMunmapped Within` 以保留未比对 read。其余 `star.*` 与 `trace.*` 是 STAR 的"
        "运行日志或 SJ 输出。当前 Krinon 完整 align CLI 尚未实现，因此这里没有 Krinon SAM，"
        "也不宣称这两份阶段输出已证明最终 SAM 等价。\n\n"
        "复现脚本：`KrinonRefactored/tools/trace/save_stitch_example.py`。"
        "保存文件时，两个程序的候选来源都是相同的 STAR 运行时窗口；"
        "比较逻辑位于 `run_stitch_diff.py`。\n"
    )
    print(json.dumps({key: manifest[key] for key in
                      ("sample_reads", "windows", "candidates", "exons",
                       "exact_stitch_match_excluding_elapsed_ns")}, indent=2))
    print(output)


if __name__ == "__main__":
    main()
