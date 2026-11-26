#!/usr/bin/env python3
"""Strict SAM differential checker for STAR and KrinonRefactored.

All body columns, optional-field order, multiplicity, and record order are
compared by default. Use --unordered only when the run's cross-read order is
allowed to vary; it still compares every complete SAM line as a multiset.
"""

import argparse
import itertools
import sys
from pathlib import Path


FIELDS = ("QNAME", "FLAG", "RNAME", "POS", "MAPQ", "CIGAR", "RNEXT",
          "PNEXT", "TLEN", "SEQ", "QUAL")


def compare_ordered_sam(star_path: Path, krinon_path: Path,
                        header_mode: str = "sq") -> int:
    """Compare ordered SAM records while retaining only one line per file."""
    def read_header(source):
        header = []
        while line := source.readline():
            if line.startswith("@"):
                header.append(line.rstrip("\n"))
            else:
                return header, line.rstrip("\n")
        return header, None

    with star_path.open() as star_file, krinon_path.open() as krinon_file:
        star_header, star_first = read_header(star_file)
        krinon_header, krinon_first = read_header(krinon_file)
        if header_mode == "sq":
            star_header = [line for line in star_header if line.startswith("@SQ\t")]
            krinon_header = [line for line in krinon_header if line.startswith("@SQ\t")]
        if header_mode != "none" and star_header != krinon_header:
            first = next((number for number, (left, right) in enumerate(
                itertools.zip_longest(star_header, krinon_header), 1)
                if left != right), None)
            raise AssertionError(f"SAM header mismatch at line {first}")
        star_records = itertools.chain(
            () if star_first is None else (star_first,),
            (line.rstrip("\n") for line in star_file))
        krinon_records = itertools.chain(
            () if krinon_first is None else (krinon_first,),
            (line.rstrip("\n") for line in krinon_file))
        count = 0
        for count, (star, krinon) in enumerate(itertools.zip_longest(
                star_records, krinon_records), 1):
            if star is None or krinon is None or star != krinon:
                raise AssertionError(
                    f"SAM body differs at record {count}: "
                    f"{describe_difference(star or '', krinon or '')}")
            if star.count("\t") < 10:
                raise ValueError(f"SAM body has fewer than 11 fields at record {count}")
        return count


def compare_unordered_sam(star_path: Path, krinon_path: Path,
                          header_mode: str = "sq") -> int:
    """Compare complete SAM records as a multiset with bounded external sorting."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools/benchmark"))
    from sam_compare_streams import sam_header, sorted_sam_records
    if sam_header(star_path, header_mode) != sam_header(krinon_path, header_mode):
        raise AssertionError("SAM header mismatch")
    count = 0
    with sorted_sam_records(star_path) as left, sorted_sam_records(krinon_path) as right:
        for count, (a, b) in enumerate(itertools.zip_longest(left, right), 1):
            if a is None or b is None or a != b:
                detail = describe_difference((a or b"").decode(errors="replace"),
                                             (b or b"").decode(errors="replace"))
                raise AssertionError(f"SAM multiset differs at sorted record {count}: {detail}")
    return count


def describe_difference(left: str, right: str) -> str:
    a = left.split("\t")
    b = right.split("\t")
    for column, (x, y) in enumerate(itertools.zip_longest(a, b), 1):
        if x != y:
            label = FIELDS[column - 1] if column <= 11 else f"TAG[{column - 12}]"
            return f"{label}: STAR={x!r}, Krinon={y!r}"
    return "record differs"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("star", type=Path)
    parser.add_argument("krinon", type=Path)
    parser.add_argument("--unordered", action="store_true")
    parser.add_argument("--header", choices=("none", "sq", "all"), default="sq")
    args = parser.parse_args()
    try:
        compare = compare_unordered_sam if args.unordered else compare_ordered_sam
        count = compare(args.star, args.krinon, args.header)
    except (AssertionError, ValueError, RuntimeError, OSError) as error:
        print(error, file=sys.stderr)
        return 1
    print(f"SAM exact: {count} records ({'unordered' if args.unordered else 'ordered'}); header={args.header}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
