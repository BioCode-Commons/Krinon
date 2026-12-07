#!/usr/bin/env python3
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

BINARY = sys.argv.pop(1)

class FragmentComparison(unittest.TestCase):
    row = 'a\t0\tchr1\t10\t255\t4M\t*\t0\t0\tACGT\tIIII\tAS:i:4\tNH:i:1'

    def compare(self, a, b, count=2):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            for name, rows in [('a', a), ('b', b)]:
                (d/name).write_text('\n'.join(sorted(rows)) + ('\n' if rows else ''))
            result = subprocess.run([BINARY, str(d/'a'), str(d/'b'), str(count), str(d/'summary'), str(d/'details')], capture_output=True, text=True)
            self.assertIn(result.returncode, [0, 1], result.stderr)
            return json.loads((d/'summary').read_text()), [json.loads(line) for line in (d/'details').read_text().splitlines()]

    def test_order_and_tags(self):
        secondary = self.row.replace('a\t0', 'a\t256')
        result, details = self.compare([self.row, secondary], [secondary, self.row.replace('AS:i:4\tNH:i:1', 'NH:i:1\tAS:i:4')])
        self.assertEqual(result['full_multiset_different_groups'], 0)
        self.assertFalse(details)

    def test_missing_group_does_not_shift_matching_groups(self):
        c = self.row.replace('a\t', 'c\t', 1)
        result, details = self.compare([self.row, c], [c])
        self.assertEqual(result['groups'], 2)
        self.assertEqual(result['full_multiset_different_groups'], 1)
        self.assertEqual(details[0]['reference_name'], 'a')

    def test_extra_duplicate_record(self):
        result, details = self.compare([self.row], [self.row, self.row])
        self.assertEqual(result['full_multiset_different_groups'], 1)
        self.assertEqual(len(details[0]['alternative']), 2)

    def test_all_annotations_count(self):
        result, _ = self.compare([self.row], [self.row.replace('NH:i:1', 'NH:i:2')], 1000)
        self.assertEqual(result['full_multiset_difference_rate'], 0.001)
        self.assertTrue(result['threshold_passed'])

    def test_empty(self):
        result, _ = self.compare([], [], 0)
        self.assertEqual(result['full_multiset_difference_rate'], 0)

    def test_unique_fastq_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            fq = d/'reads.fastq'
            fq.write_text('@SRR.1 1/1\nAC\n+\nII\n@SRR.2 2/1\nAG\n+\nII\n')
            args = [BINARY, '--verify-fastq', str(fq), 'SRR', '2', str(d/'identity.json')]
            result = subprocess.run(args, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            (d/'ids').write_text('2\n')
            extraction = [BINARY, '--extract-fastq', str(fq), 'SRR', '2', str(d/'ids'), str(d/'subset.fastq'), str(d/'identity.json')]
            self.assertEqual(subprocess.run(extraction, capture_output=True).returncode, 0)
            self.assertEqual((d/'subset.fastq').read_text(), '@SRR.2 2/1\nAG\n+\nII\n')
            fq.write_text(fq.read_text().replace('@SRR.2', '@SRR.1'))
            self.assertEqual(subprocess.run(args, capture_output=True).returncode, 2)

    def test_unsorted_index_matches_sorted_exact_comparison(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            first = self.row.replace('a\t', 'SRR.1\t', 1)
            second = self.row.replace('a\t', 'SRR.2\t', 1)
            (d/'a').write_text(second + '\n' + first + '\n' + first + '\n')
            (d/'b').write_text(first.replace('AS:i:4\tNH:i:1', 'NH:i:1\tAS:i:4') + '\n' + second + '\n')
            args = [BINARY, '--indexed', str(d/'a'), str(d/'b'), 'SRR', '2', str(d/'summary'), str(d/'details')]
            self.assertEqual(subprocess.run(args, capture_output=True).returncode, 1)
            result = json.loads((d/'summary').read_text())
            self.assertEqual(result['groups'], 2)
            self.assertEqual(result['full_multiset_different_groups'], 1)
            details = [json.loads(line) for line in (d/'details').read_text().splitlines()]
            self.assertEqual(details[0]['reference_name'], 'SRR.1')
            (d/'b').write_text(first.replace('SRR.1', 'SRR.01') + '\n')
            self.assertEqual(subprocess.run(args, capture_output=True).returncode, 2)

if __name__ == '__main__':
    unittest.main()
