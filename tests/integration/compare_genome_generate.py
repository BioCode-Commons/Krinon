#!/usr/bin/env python3
"""Compare a Krinon SAIS build with STAR's GenomeGenerate reference products."""

import argparse
import struct
from pathlib import Path


def krinon_genome(path: Path) -> bytes:
    data = path.read_bytes()
    magic, version, _, chromosomes, forward_size, junctions, synthetic_size, _ = (
        struct.unpack_from("<4sIIIQQQQ", data)
    )
    if magic != b"KREF" or version != 1:
        raise ValueError("unsupported Krinon reference format")
    offset = 48
    for _ in range(chromosomes):
        name_size = struct.unpack_from("<I", data, offset)[0]
        offset += 4 + name_size + 16
    forward = data[offset : offset + forward_size]
    offset += forward_size + junctions * 60
    synthetic = data[offset : offset + synthetic_size]
    if len(forward) != forward_size or len(synthetic) != synthetic_size:
        raise ValueError("truncated Krinon reference")
    return forward + synthetic


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star", type=Path, required=True)
    parser.add_argument("--krinon", type=Path, required=True)
    args = parser.parse_args()
    failures = []
    products = [
        "chrName.txt", "chrLength.txt", "chrStart.txt", "chrNameLength.txt",
        "geneInfo.tab", "exonGeTrInfo.tab", "transcriptInfo.tab", "exonInfo.tab",
        "sjdbList.fromGTF.out.tab", "sjdbList.out.tab", "sjdbInfo.txt",
    ]
    for name in products:
        star_file, krinon_file = args.star / name, args.krinon / name
        if not star_file.exists() and not krinon_file.exists():
            continue
        if not star_file.exists() or not krinon_file.exists() or (
            star_file.read_bytes() != krinon_file.read_bytes()
        ):
            failures.append(name)
    if krinon_genome(args.krinon / "reference.bin") != (args.star / "Genome").read_bytes():
        failures.append("Genome sequence")
    if failures:
        print("DIFFERENT: " + ", ".join(failures))
        return 1
    print("MATCH: Genome sequence and all available chromosome/GTF/SJ tables")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
