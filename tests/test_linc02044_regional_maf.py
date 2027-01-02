"""Offline checks for the LINC02044 regional frequency comparison."""
import math
import sys
import unittest
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_linc02044_coverage import Site, evidence_weights, rows
from audit_linc02044_regional_maf import OUT, TISSUES, compare_tissue, tissue_frequency


def marker(index):
    variant = f'chr3_{index}_G_A'
    shared = dict(tissue=TISSUES[0], build='GRCh38', chr='3', pos=str(index),
                  other_allele='G', effect_allele='A')
    fit = dict(**shared, eqtl_source_variant=variant, eqtl_source_row=str(index),
               eqtl_rsids=f'rs{index}', gwas_rsids=f'rs{index}',
               beta_gwas='0', se_gwas='0.2', beta_eqtl_aligned='0', se_eqtl='0.15', sdY='1')
    source = dict(**shared, source_variant=variant, source_rsid=f'rs{index}', an='10', maf='0.3')
    return fit, source


class RegionalFrequencyTests(unittest.TestCase):
    def test_sample_count_and_variant_checks(self):
        fit, source = marker(1)
        reduced = source | dict(an='8', maf='0.25')
        self.assertEqual(tissue_frequency(fit, reduced, TISSUES[0], 10), (8, Fraction(1, 4)))
        for change in [dict(an='0'), dict(an='9'), dict(an='12'), dict(maf='0.51'),
                       dict(maf='NaN'), dict(tissue=TISSUES[1]), dict(source_rsid='rs2'),
                       dict(build='GRCh37'), dict(pos='2'), dict(effect_allele='T')]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                tissue_frequency(fit, source | change, TISSUES[0], 10)

    def test_zero_tie_and_missing_keep_distinct_denominators(self):
        selected, source = {}, {}
        for i in range(1, 4):
            fit, source[i] = marker(i)
            selected[i] = (fit, fit, '10')
        source[2].update(an='8', maf='0.125')
        sites = [Site('both', dict(EUR=Fraction(1, 5), EAS=Fraction(2, 5))),
                 Site('EUR_only', dict(EUR=Fraction(2, 5), EAS=Fraction(0))),
                 Site('position_absent')]
        groups = {r['subset']: r for r in compare_tissue(selected, sites, source, TISSUES[0],
                                                        10, evidence_weights(selected))}
        self.assertEqual(groups['all']['n_compared'], 2)
        self.assertEqual(groups['all']['n_tied'], 1)
        self.assertEqual(groups['both']['n_tied'], 1)
        self.assertEqual(groups['reduced_an']['n_EAS_closer'], 1)
        self.assertEqual(groups['all']['EAS_median_gap_pp'], '11.250000')
        self.assertEqual(groups['unavailable']['EUR_median_gap_pp'], 'NA')
        self.assertAlmostEqual(float(groups['unavailable']['share_given_h4']), 1 / 3)
        self.assertAlmostEqual(float(groups['full_an']['eqtl_abf_share']), 2 / 3)

    def test_published_partitions_reconcile_with_reference_coverage(self):
        result = list(rows(OUT / 'linc02044_regional_maf.tsv'))
        coverage = {r['category']: r for r in rows(OUT / 'linc02044_coverage.tsv')}
        self.assertEqual(len(result), 16)
        for tissue, n_low, n_eur in zip(TISSUES, (42, 44), (2940, 2963), strict=True):
            table = {r['subset']: r for r in result if r['tissue'] == tissue}
            self.assertEqual(int(table['reduced_an']['n']), n_low)
            self.assertEqual(int(table['all']['n_EUR_closer']), n_eur)
            self.assertEqual(int(table['all']['n_compared']), 3220)
            self.assertEqual(table['both']['n'], coverage['both']['n'])
            prefix = tissue.split('_')[1].lower()
            self.assertEqual(table['both']['eqtl_abf_share'], coverage['both'][prefix + '_abf_share'])
            for partition in [('full_an', 'reduced_an'), ('EUR_closer', 'EAS_closer', 'tie', 'unavailable')]:
                self.assertEqual(sum(int(table[k]['n']) for k in partition), 3248)
                for field in ('gwas_abf_share', 'eqtl_abf_share', 'share_given_h4'):
                    total = math.fsum(float(table[k][field]) for k in partition)
                    self.assertAlmostEqual(total, 1, delta=1e-10)
