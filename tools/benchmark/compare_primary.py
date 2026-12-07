#!/usr/bin/env python3
"""Compare input-ordered SAM streams, separating primary and multimap differences.

Run both aligners with unmapped records retained. Input QNAME groups must occur
in the same order by default; --unordered externally sorts both streams first.
"""

import argparse
from collections import Counter
from itertools import groupby, zip_longest
import json
from pathlib import Path


def records(path, unordered=False):
    if unordered:
        from sam_compare_streams import sorted_sam_records
        with sorted_sam_records(path) as stream:
            for line in stream:
                yield line.decode()
        return
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith("@"):
                continue
            if line.count("\t") < 10:
                raise ValueError(f"Malformed SAM row in {path}")
            yield line.rstrip("\n")


def tags(row):
    return {tag.split(":", 1)[0]: tag.split(":", 2)[-1] for tag in row[11:]}


def primary(row):
    return not (int(row[1]) & (0x100 | 0x800))


def primary_key(row):
    values = tags(row)
    return tuple(row[i] for i in (0, 1, 2, 3, 5, 6, 7, 8)) + (values.get("AS"), values.get("nM"))


def full_key(row):
    return tuple(row[:11]) + tuple(sorted(row[11:]))


def compare(reference, alternative, example_limit=10, *, unordered=False, input_fragments=None, differences=None):
    result = {name: 0 for name in (
        "groups", "reference_records", "alternative_records", "primary_different_groups",
        "primary_annotation_different_groups", "secondary_set_different_groups",
        "secondary_annotation_different_groups", "mapq_different_groups",
        "nh_different_groups", "hi_different_groups",
        "record_order_different_groups", "full_record_different_groups", "full_multiset_different_groups")}
    result["examples"] = []
    groups = lambda path: ((name, list(rows)) for name, rows in groupby(records(path, unordered), key=lambda row: row.partition("\t")[0]))
    def joined():
        if not unordered:
            yield from zip_longest(groups(reference), groups(alternative), fillvalue=(None, []))
            return
        # Missing/extra names must not shift all later groups out of alignment.
        left, right = iter(groups(reference)), iter(groups(alternative))
        a, b = next(left, None), next(right, None)
        while a is not None or b is not None:
            if b is None or (a is not None and a[0] < b[0]):
                yield a, (None, [])
                a = next(left, None)
            elif a is None or b[0] < a[0]:
                yield (None, []), b
                b = next(right, None)
            else:
                yield a, b
                a, b = next(left, None), next(right, None)
    for left, right in joined():
        name_a, a = left
        name_b, b = right
        result["groups"] += 1
        result["reference_records"] += len(a)
        result["alternative_records"] += len(b)
        if name_a == name_b and a == b:
            continue
        a = [row.split("\t") for row in a]
        b = [row.split("\t") for row in b]
        pa = sorted((primary_key(row) for row in a if primary(row)), key=repr)
        pb = sorted((primary_key(row) for row in b if primary(row)), key=repr)
        primary_diff = name_a != name_b or pa != pb
        result["primary_different_groups"] += primary_diff
        annotations = lambda rows, is_primary: Counter(
            (primary_key(row), row[4], *(tags(row).get(tag) for tag in ("NH", "HI")))
            for row in rows if primary(row) == is_primary)
        result["primary_annotation_different_groups"] += annotations(a, True) != annotations(b, True)
        result["secondary_annotation_different_groups"] += annotations(a, False) != annotations(b, False)
        for name, field in (("mapq", None), ("nh", "NH"), ("hi", "HI")):
            values = lambda rows: Counter((primary_key(row), row[4] if field is None else tags(row).get(field))
                                          for row in rows)
            result[name + "_different_groups"] += values(a) != values(b)
        sa = Counter(primary_key(row) for row in a if not primary(row))
        sb = Counter(primary_key(row) for row in b if not primary(row))
        result["secondary_set_different_groups"] += sa != sb
        fa, fb = list(map(full_key, a)), list(map(full_key, b))
        result["record_order_different_groups"] += Counter(fa) == Counter(fb) and fa != fb
        result["full_record_different_groups"] += fa != fb
        multiset_diff = name_a != name_b or Counter(fa) != Counter(fb)
        result["full_multiset_different_groups"] += multiset_diff
        if multiset_diff and differences is not None:
            differences.write(json.dumps({"reference_name": name_a, "alternative_name": name_b,
                "primary_diff": primary_diff, "reference": ["\t".join(row) for row in a],
                "alternative": ["\t".join(row) for row in b]}) + "\n")
        if fa != fb and len(result["examples"]) < example_limit:
            result["examples"].append({"group": result["groups"], "reference_name": name_a,
                "alternative_name": name_b, "primary_diff": primary_diff,
                "reference": ["\t".join(row) for row in a[:20]],
                "alternative": ["\t".join(row) for row in b[:20]]})
    denominator = result["groups"] if input_fragments is None else input_fragments
    if denominator < result["groups"] or denominator < 0:
        raise ValueError("input fragment count is smaller than the compared fragment union")
    result["input_fragments"] = denominator
    result["full_multiset_difference_rate"] = result["full_multiset_different_groups"] / denominator if denominator else 0.0
    result["primary_equal"] = result["primary_different_groups"] == 0
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("alternative", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--unordered", action="store_true", help="Externally sort records before grouping")
    parser.add_argument("--input-fragments", type=int, help="Include fragments with no SAM records on either side")
    parser.add_argument("--max-difference-rate", type=float, help="Gate on all-field unordered fragment multiset differences")
    parser.add_argument("--differences", type=Path, help="Write every changed fragment, without truncating its records")
    args = parser.parse_args()
    from contextlib import nullcontext
    if args.max_difference_rate is not None and not 0 <= args.max_difference_rate <= 1:
        parser.error("--max-difference-rate must be between 0 and 1")
    with (args.differences.open("w") if args.differences else nullcontext()) as details:
        result = compare(args.reference, args.alternative, unordered=args.unordered,
            input_fragments=args.input_fragments, differences=details)
    text = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    print(text, end="")
    if args.max_difference_rate is not None:
        return 0 if result["full_multiset_difference_rate"] <= args.max_difference_rate else 1
    return 0 if result["primary_equal"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
