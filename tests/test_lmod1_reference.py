"""Offline checks of reference allele orientation and frequency limits on haplotype r²."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_lmod1_reference import OUT, effect_counts, max_r2, rows


class ReferenceTest(unittest.TestCase):
    def test_bound_matches_all_feasible_joint_counts(self):
        for n in range(2, 12):
            for a in range(1, n):
                for b in range(1, n):
                    p, q = a / n, b / n
                    feasible = [x for x in range(n + 1) if min(x, a-x, b-x, n-a-b+x) >= 0]
                    maximum = max((x/n - p*q)**2 for x in feasible) / (p * (1-p) * q * (1-q))
                    self.assertAlmostEqual(max_r2(a, b, n), maximum)
        self.assertIsNone(max_r2(0, 1, 8))
        self.assertIsNone(max_r2(3, 8, 8))
        with self.assertRaises(ValueError):
            max_r2(9, 1, 8)

    def test_allele_orientation_and_incomplete_calls(self):
        target = dict(effect_allele='C', other_allele='T', pos=1)
        fields = ['1', '1', '.', 'C', 'T', '100', 'PASS', 'AC=1;AN=5008;EUR_AF=0.25', 'GT']
        fields += ['0|1'] + ['0|0'] * 2503
        indices = {'EUR': [0, 1]}
        self.assertEqual(dict(effect_counts(target, fields, indices)), {'EUR': 3})
        target.update(effect_allele='T', other_allele='C')
        self.assertEqual(dict(effect_counts(target, fields, indices)), {'EUR': 1})
        with self.assertRaisesRegex(ValueError, 'allele pair'):
            list(effect_counts(target | {'other_allele': 'A'}, fields, indices))
        fields[9] = '.|.'
        with self.assertRaisesRegex(ValueError, 'complete'):
            list(effect_counts(target, fields, indices))

    def test_saved_counts_and_undefined_pairs(self):
        saved = list(rows(OUT / 'lmod1_reference.tsv'))
        table = {(int(r['rank']), r['panel']): r for r in saved}
        coverage = {int(r['rank']): r for r in rows(OUT / 'lmod1_coverage.tsv')}
        self.assertEqual(len(table), len(saved))
        self.assertEqual(set(table), {(i, p) for i in [*range(1, 26), 28] for p in ('EUR', 'EAS')})
        for pop, n, variable in [('EUR', 1006, {5}), ('EAS', 1008, set(range(1, 25)) - {5, 7})]:
            for i in [*range(1, 26), 28]:
                r = table[i, pop]
                for field in ('rsid', 'effect_allele', 'other_allele'):
                    self.assertEqual(r[field], coverage[i][field])
                self.assertEqual(r['key_grch38'], coverage[i]['key'])
                ac = int(r['allele_count'])
                self.assertEqual(int(r['allele_number']), n)
                self.assertAlmostEqual(float(r['panel_eaf']), ac/n, delta=5.1e-9)
                self.assertEqual(0 < ac < n, i in variable or i > 24)
                self.assertEqual(r['status'], 'polymorphic' if 0 < ac < n else 'monomorphic')
                for j in (25, 28):
                    other = table[j, pop]
                    bound = r['max_r2_' + other['rsid']]
                    if i in variable:
                        self.assertAlmostEqual(float(bound), max_r2(ac, int(other['allele_count']), n), delta=1e-11)
                        self.assertLess(float(bound), 0.013)
                    else:
                        self.assertEqual(bound, 'NA')
