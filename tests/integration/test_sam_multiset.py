#!/usr/bin/env python3
"""Unordered comparison must preserve every field and duplicate multiplicity."""
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'tools/benchmark'))
from sam_compare_streams import gnu_sort
from compare_primary import compare
from compare_sam import compare_ordered_sam, compare_unordered_sam

try:
    available=bool(gnu_sort() and shutil.which('zstd'))
except RuntimeError:
    available=False


@unittest.skipUnless(available,'GNU sort and zstd required for external SAM comparison')
class SamMultiset(unittest.TestCase):
    header='@HD\tVN:1.4\n@SQ\tSN:chr1\tLN:100\n'
    row='r1\t0\tchr1\t10\t255\t4M\t*\t0\t0\tACGT\tIIII\tAS:i:4\tNH:i:1\n'
    def setUp(self):
        self.temporary=tempfile.TemporaryDirectory()
        self.root=Path(self.temporary.name)
        self.left=self.root/'left.sam';self.right=self.root/'right.sam'
    def tearDown(self):
        self.assertFalse(list(self.root.glob('.sam-compare-*')),'temporary sort files leaked')
        self.temporary.cleanup()
    def write(self,left,right):
        self.left.write_text(self.header+left);self.right.write_text(self.header+right)
    def test_order_and_duplicate_counts(self):
        b=self.row.replace('r1\t','r2\t');self.write(self.row+b+self.row,b+self.row+self.row)
        self.assertEqual(compare_unordered_sam(self.left,self.right),3)
        with self.assertRaises(AssertionError):compare_ordered_sam(self.left,self.right)
        result=compare(self.left,self.right,unordered=True)
        self.assertTrue(result['primary_equal']);self.assertEqual(result['full_record_different_groups'],0)
    def test_missing_duplicate(self):
        self.write(self.row*2,self.row)
        with self.assertRaises(AssertionError):compare_unordered_sam(self.left,self.right)
    def test_changed_field_and_tag(self):
        for other in (self.row.replace('\t10\t','\t11\t'),self.row.replace('AS:i:4','AS:i:3')):
            self.write(self.row,other)
            with self.assertRaises(AssertionError):compare_unordered_sam(self.left,self.right)
    def test_header(self):
        self.write(self.row,self.row)
        self.right.write_text(self.right.read_text().replace('LN:100','LN:101'))
        with self.assertRaises(AssertionError):compare_unordered_sam(self.left,self.right)
        self.assertEqual(compare_unordered_sam(self.left,self.right,'none'),1)
    def test_empty(self):
        self.write('','');self.assertEqual(compare_unordered_sam(self.left,self.right),0)
    def test_malformed(self):
        self.write('invalid\n','invalid\n')
        with self.assertRaises(ValueError):compare_unordered_sam(self.left,self.right)

if __name__=='__main__':unittest.main()
