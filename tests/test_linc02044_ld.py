"""Check LINC02044 reference alignment and LD without downloading any genotypes."""
import math
import sys
import unittest
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_linc02044_ld import MARKERS, OUT, match_positions, pair_stats, rows

POSITIONS = dict(zip(MARKERS, (112903888, 112825573, 112733480), strict=True))


class LincLDTest(unittest.TestCase):
    def test_phase_and_coding(self):
        # Same G dosages, but opposite phase in the double heterozygote.
        x = [0, 0, 0, 1, 1, 1]
        y = [0, 0, 1, 0, 1, 1]
        stats = pair_stats(x, y)
        self.assertAlmostEqual(float(stats['haplotype_r']), 1 / 3)
        self.assertAlmostEqual(float(stats['dosage_r']), 1)
        flipped = pair_stats(x, [1 - value for value in y])
        for kind in ('haplotype', 'dosage'):
            self.assertEqual(float(stats[kind + '_r']), -float(flipped[kind + '_r']))
            self.assertEqual(stats[kind + '_r2'], flipped[kind + '_r2'])
        for bad in ([1] * 6, y[:-1], [0, 1, 2, 0, 0, 1]):
            with self.assertRaises(ValueError):
                pair_stats(x, bad)

    def test_two_tissues_and_submitted_coordinates(self):
        fits = list(rows(OUT / 'linc02044_precision.tsv'))
        raw = [dict(rsid=rsid, chromosome='3', base_pair_location=str(pos38),
                    Variant_id=f'3:{POSITIONS[rsid]}_A/G', effect_allele='G', other_allele='A',
                    hm_code='10') for rsid, pos38 in zip(MARKERS, (113185041, 113106726, 113014633))]
        self.assertEqual(match_positions(reversed(raw), fits), POSITIONS)
        for bad in (raw[:2], raw + [raw[1]], [raw[0] | {'Variant_id': '3:112903888_G/A'}, *raw[1:]]):
            with self.assertRaises(ValueError):
                match_positions(bad, fits)
        for field, value in [('effect_allele', 'A'), ('key', '3:1:A:G'), ('gene_id', 'other')]:
            with self.assertRaises(ValueError):
                match_positions(raw, [*fits[:-1], fits[-1] | {field: value}])

    def test_published_counts_and_correlations(self):
        saved = list(rows(OUT / 'linc02044_ld.tsv'))
        counts = {'EUR': (489, 392, 823), 'EAS': (322, 731, 743)}
        self.assertCountEqual([(r['panel'], r['rsid1'], r['rsid2']) for r in saved],
                              [(p, a, b) for p in counts for a, b in combinations(MARKERS, 2)])
        for r in saved:
            pop, x, y = r['panel'], r['rsid1'], r['rsid2']
            expected = dict(zip(MARKERS, counts[pop]))
            self.assertEqual((int(r['pos1_grch37']), int(r['pos2_grch37'])), (POSITIONS[x], POSITIONS[y]))
            aa, ag, ga, gg = [int(r['n_' + pair]) for pair in ('AA', 'AG', 'GA', 'GG')]
            self.assertEqual(int(r['n_people']), {'EUR': 503, 'EAS': 504}[pop])
            self.assertEqual(aa + ag + ga + gg, 2 * int(r['n_people']))
            self.assertEqual((ga + gg, ag + gg), (expected[x], expected[y]))
            phi = (aa * gg - ag * ga) / math.sqrt((aa + ag) * (ga + gg) * (aa + ga) * (ag + gg))
            self.assertAlmostEqual(float(r['haplotype_r']), phi, delta=5.1e-10)
            self.assertAlmostEqual(float(r['haplotype_r2']), phi ** 2, delta=5.1e-10)
            self.assertAlmostEqual(float(r['dosage_r2']), float(r['dosage_r']) ** 2, delta=1.5e-9)
