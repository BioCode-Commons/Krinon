#!/usr/bin/env python3
import importlib.util
from pathlib import Path
import unittest

path = Path(__file__).resolve().parents[2] / 'tools/benchmark/explain_stitch_diff.py'
spec = importlib.util.spec_from_file_location('explain', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

def row(cigar, score, hi=1):
    return f'r\t0\tchr1\t10\t3\t{cigar}\t*\t0\t0\tACGT\tIIII\tAS:i:{score}\tnM:i:0\tNH:i:2\tHI:i:{hi}'

def explain(a, b):
    return module.explain({'reference_name': 'r', 'alternative_name': 'r', 'reference': a, 'alternative': b})

class Explanations(unittest.TestCase):
    def test_same_score_subset_removed(self):
        result = explain([row('2M2S', 2), row('4M', 2, 2)], [row('4M', 2)])
        self.assertEqual(result['reason'], 'nonlower_score_cover_removes_subset')
        self.assertEqual(len(result['witnesses']), 1)

    def test_higher_score_subset_protected(self):
        self.assertEqual(explain([row('4M', 2)], [row('4M', 2), row('2M2S', 3, 2)])['reason'], 'higher_score_subset_protected')

    def test_protected_subset_raises_selection_threshold(self):
        change = {'reference_name': 'r', 'alternative_name': 'r',
            'reference': [row('2M5N2M', 2), row('2M9N2M', 1, 2)],
            'alternative': [row('2M2S', 3), row('2M5N2M', 2, 2)]}
        self.assertTrue(module.explain(change)['reason'].startswith('unexplained'))
        result = module.explain(change, score_range=1)
        self.assertEqual(result['reason'], 'higher_score_subset_raises_score_threshold')
        self.assertEqual(result['witnesses'][-1]['new_minimum_score'], 2)
        # A larger actual range keeps the removed candidate eligible: do not
        # excuse its loss merely because the best score increased.
        self.assertTrue(module.explain(change, score_range=2)['reason'].startswith('unexplained'))

    def test_lower_score_subset_addition_is_not_excused(self):
        self.assertTrue(explain([row('4M', 3)], [row('4M', 3), row('2M2S', 2, 2)])['reason'].startswith('unexplained'))

    def test_score_changes_are_not_order_only(self):
        self.assertTrue(explain([row('4M', 3)], [row('4M', 2)])['reason'].startswith('unexplained'))

    def test_mismatch_change_is_not_order_only(self):
        changed = row('4M', 2).replace('nM:i:0', 'nM:i:1')
        self.assertNotEqual(explain([row('4M', 2)], [changed])['reason'], 'same_candidates_selection_order_or_annotations')

    def test_ablation_requires_exact_final_record_reproduction(self):
        change = {'reference_name': 'r', 'alternative_name': 'r',
                  'reference': [row('2M2S', 2)], 'alternative': [row('4M', 4)]}
        self.assertEqual(module.explain(change, change, change)['reason'], 'ungapped_merge_enabled')
        wrong = {**change, 'alternative': [row('4M', 3)]}
        with self.assertRaises(ValueError):
            module.explain(change, wrong, change)
        with self.assertRaises(ValueError):
            module.explain(change, change, wrong)

if __name__ == '__main__':
    unittest.main()
