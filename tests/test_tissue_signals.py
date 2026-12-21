"""Check the published tissue comparison against the aligned inputs, including the non-hit."""
import math
import sys
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from report_real_coloc import group, independent_posteriors, labf, logsum, rows, sha


class TissueSignalsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fits = defaultdict(list)
        for row in rows(ROOT / 'results/followup/tissue_signals.tsv'):
            cls.fits[group(row)].append(row)
        cls.inputs = defaultdict(list)
        path = 'data/processed/harmonization/shared.aligned.tsv.gz'
        manifest = ROOT / 'results/coloc/20260923_094957_real/input_sha256.tsv'
        if sha(ROOT / path) != next(r['sha256'] for r in rows(manifest) if r['path'] == path):
            raise ValueError('Aligned input differs from the September analysis')
        for row in rows(ROOT / path):
            if group(row) in cls.fits:
                cls.inputs[group(row)].append(row)

    def test_same_gwas_rows_across_paired_tissues(self):
        paired = {}
        for key, fits in self.fits.items():
            name = fits[0]['gene_symbol']
            variants = {r['key']: tuple(r[f] for f in ('effect_allele', 'other_allele', 'beta_gwas',
                        'se_gwas', 'p_gwas', 'gwas_source_row')) for r in self.inputs[key]}
            self.assertEqual(len(variants), len(self.inputs[key]))
            self.assertEqual(len(variants), {'LINC02044': 3248, 'ACTR1B': 1100, 'LMOD1': 2594}[name])
            self.assertEqual(variants, paired.setdefault(name, variants))

    def test_posterior_and_conditional_snp_rank(self):
        for key, fits in self.fits.items():
            data = self.inputs[key]
            g = [labf(float(r['beta_gwas']), float(r['se_gwas']), 0.2) for r in data]
            e = [labf(float(r['beta_eqtl_aligned']), float(r['se_eqtl']), 0.15 * float(r['sdY']))
                 for r in data]
            joint = [a + b for a, b in zip(g, e)]
            stats = logsum(g), logsum(e), logsum(joint)
            best = data[joint.index(max(joint))]
            rank = 1 + sum(float(r['p_eqtl']) < float(best['p_eqtl']) for r in data)
            self.assertEqual(sorted(float(r['p12']) for r in fits), [1e-6, 1e-5, 1e-4])
            for r in fits:
                self.assertEqual(int(r['nsnps']), len(data))
                self.assertEqual(r['h4_rsid'], best['gwas_rsids'])
                self.assertEqual(r['effect_allele'], best['effect_allele'])
                self.assertEqual(float(r['beta_eqtl']), float(best['beta_eqtl_aligned']))
                self.assertEqual(int(r['eqtl_p_rank']), rank)
                self.assertAlmostEqual(float(r['snp_pp_given_h4']), math.exp(max(joint) - stats[2]), delta=1e-10)
                pp = independent_posteriors(stats, 1e-4, 1e-4, float(r['p12']))
                for i, expected in enumerate(pp):
                    self.assertAlmostEqual(float(r[f'PP_H{i}']), expected, delta=1e-10)

    def test_sigmoid_is_retained_even_when_h4_is_below_threshold(self):
        passed = {(fits[0]['gene_symbol'], key[2]): sum(float(r['PP_H4']) >= 0.8 for r in fits)
                  for key, fits in self.fits.items()}
        self.assertEqual(len(self.fits), 5)
        self.assertEqual(passed, {('LINC02044', 'Colon_Sigmoid'): 0, ('LINC02044', 'Colon_Transverse'): 3,
                                  ('ACTR1B', 'Colon_Sigmoid'): 3, ('ACTR1B', 'Colon_Transverse'): 3,
                                  ('LMOD1', 'Colon_Sigmoid'): 3})
