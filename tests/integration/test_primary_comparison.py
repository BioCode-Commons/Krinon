#!/usr/bin/env python3
import importlib.util
from pathlib import Path
import tempfile
import unittest

path = Path(__file__).resolve().parents[2] / "tools/benchmark/compare_primary.py"
spec = importlib.util.spec_from_file_location("compare_primary", path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class PrimaryComparison(unittest.TestCase):
    row = "read\t0\tchr1\t10\t255\t20M\t*\t0\t0\tACGT\tIIII\tAS:i:20\tnM:i:0\tNH:i:1\tHI:i:1\n"

    def compare(self, other, reference=None):
        with tempfile.TemporaryDirectory() as directory:
            left, right = Path(directory) / "left.sam", Path(directory) / "right.sam"
            left.write_text(self.row if reference is None else reference)
            right.write_text(other)
            return module.compare(left, right)

    def test_primary_position(self):
        self.assertFalse(self.compare(self.row.replace("\t10\t", "\t11\t"))["primary_equal"])

    def test_primary_score(self):
        self.assertFalse(self.compare(self.row.replace("AS:i:20", "AS:i:19"))["primary_equal"])

    def test_primary_mapping_status(self):
        self.assertFalse(self.compare(self.row.replace("read\t0", "read\t4"))["primary_equal"])

    def test_multimap_tags_are_separate(self):
        result = self.compare(self.row.replace("\t255\t", "\t3\t").replace("NH:i:1", "NH:i:2"))
        self.assertTrue(result["primary_equal"])
        self.assertEqual(result["primary_annotation_different_groups"], 1)
        self.assertEqual(result["mapq_different_groups"], 1)
        self.assertEqual(result["nh_different_groups"], 1)
        self.assertEqual(result["hi_different_groups"], 0)

    def test_annotations_stay_attached_to_their_mate(self):
        first = self.row.replace("read\t0", "read\t64")
        second = self.row.replace("read\t0", "read\t128").replace("\t255\t", "\t3\t")
        result = self.compare(first.replace("\t255\t", "\t3\t") + second.replace("\t3\t", "\t255\t"), first + second)
        self.assertTrue(result["primary_equal"])
        self.assertEqual(result["primary_annotation_different_groups"], 1)

    def test_secondary_tags_are_separate(self):
        secondary = self.row.replace("read\t0", "read\t256")
        result = self.compare(self.row + secondary.replace("HI:i:1", "HI:i:2"), self.row + secondary)
        self.assertTrue(result["primary_equal"])
        self.assertEqual(result["secondary_set_different_groups"], 0)
        self.assertEqual(result["secondary_annotation_different_groups"], 1)
        self.assertEqual(result["hi_different_groups"], 1)

    def test_secondary_is_separate(self):
        result = self.compare(self.row + self.row.replace("read\t0", "read\t256"))
        self.assertTrue(result["primary_equal"])
        self.assertEqual(result["secondary_set_different_groups"], 1)

    def test_missing_group(self):
        self.assertFalse(self.compare("")["primary_equal"])

    def test_full_multiset_ignores_record_order(self):
        secondary = self.row.replace("read\t0", "read\t256")
        result = self.compare(secondary + self.row, self.row + secondary)
        self.assertEqual(result["record_order_different_groups"], 1)
        self.assertEqual(result["full_multiset_different_groups"], 0)

    def test_full_multiset_ignores_tag_order(self):
        self.assertEqual(self.compare(self.row.replace("NH:i:1\tHI:i:1", "HI:i:1\tNH:i:1"))["full_multiset_different_groups"], 0)

    def test_full_multiset_keeps_duplicate_multiplicity(self):
        self.assertEqual(self.compare(self.row + self.row)["full_multiset_different_groups"], 1)

    def test_full_multiset_includes_annotations(self):
        self.assertEqual(self.compare(self.row.replace("NH:i:1", "NH:i:2"))["full_multiset_different_groups"], 1)

    def test_denominator_and_complete_details(self):
        import io
        with tempfile.TemporaryDirectory() as directory:
            a, b = Path(directory) / "a.sam", Path(directory) / "b.sam"
            a.write_text(self.row)
            b.write_text(self.row.replace("AS:i:20", "AS:i:19"))
            details = io.StringIO()
            result = module.compare(a, b, input_fragments=1000, differences=details)
            self.assertEqual(result["full_multiset_difference_rate"], 0.001)
            self.assertIn("AS:i:19", details.getvalue())


if __name__ == "__main__":
    unittest.main()
