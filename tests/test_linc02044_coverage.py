"""Offline tests for reference coverage, allele coding and full-input weights."""
import gzip
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_linc02044_coverage import OUT, classify, coverage, rows, submitted_position, summarize

PANELS = {'EUR': [0, 1], 'EAS': [2, 3]}


def vcf(eur, eas):
    calls = eur + eas + ['0|0'] * 2500
    counts = [sum(gt.count('1') for gt in group) for group in (eur, eas)]
    info = f'AN=5008;AC={sum(counts)};EUR_AF={counts[0]/4};EAS_AF={counts[1]/4}'
    return ['3', '50', '.', 'G', 'A', '100', 'PASS', info, 'GT', *calls]


class LincCoverageTest(unittest.TestCase):
    def test_original_order_is_checked_without_flipping_the_harmonised_beta_again(self):
        fit = dict(key='3:113596175:A:G', gwas_rsids='rs12490723', other_allele='G',
                   effect_allele='A', beta_gwas='0.1', se_gwas='0.2', p_gwas='0.6')
        raw = dict(Variant_id='3:113315022_A/G', chromosome='3', base_pair_location='113596175',
                   rsid='rs12490723', hm_code='11', other_allele='G', effect_allele='A',
                   beta='0.1', standard_error='0.2', p_value='0.6')
        self.assertEqual(submitted_position(raw, fit), 113315022)
        for change in (dict(hm_code='10'), dict(beta='-0.1'), dict(base_pair_location='113596174')):
            with self.assertRaises(ValueError):
                submitted_position(raw | change, fit)

    def test_panel_variance_and_allele_representation(self):
        var, ref, alt = ['0|0', '0|1'], ['0|0'] * 2, ['1|1'] * 2
        for eur, eas, label in [(var, var, 'both'), (var, alt, 'EUR_only'),
                                (ref, var, 'EAS_only'), (ref, alt, 'neither')]:
            site = classify('G', 'A', vcf(eur, eas), PANELS)
            self.assertEqual(site.category, label)
            self.assertEqual(site.maf, {'EUR': 0.25 if eur == var else 0,
                                        'EAS': 0.25 if eas == var else 0})
        self.assertEqual(classify('G', 'A', vcf(['1|0', '1|1'], ref), PANELS).maf['EUR'], 0.25)
        with self.assertRaisesRegex(ValueError, 'heterozygous'):
            classify('G', 'A', vcf(['0|1', '1|0'], var), PANELS)
        for a, b, label in [('G', 'C,A', 'multi_exact'), ('GT', 'AT,G', 'multi_padded'),
                            ('GT', 'AG,G', 'allele_mismatch'), ('G', 'T', 'allele_mismatch')]:
            site = classify('G', 'A', ['3', '50', '.', a, b], PANELS)
            self.assertEqual(site.category, label)
            self.assertIsNone(site.maf)

    def test_absence_requires_flanks_and_duplicate_records_fail(self):
        selected = {p: (dict(other_allele='G', effect_allele='A'), None, '10') for p in (50, 51)}
        def block(*positions):
            lines = ''.join(f'3\t{p}\t.\tG\tC,A\n' for p in positions)
            return gzip.compress(('partial\n' + lines + 'partial').encode())
        sites = coverage(block(40, 50, 60), selected, PANELS)
        self.assertEqual([s.category for s in sites], ['multi_exact', 'position_absent'])
        self.assertTrue(all(s.maf is None for s in sites))
        for bad in (block(50, 60), block(40, 50), block(40, 50, 50, 60)):
            with self.assertRaises(ValueError):
                coverage(bad, selected, PANELS)

    def test_full_denominator_includes_absent_markers(self):
        z = dict(beta_gwas='0', se_gwas='0.2', beta_eqtl_aligned='0', se_eqtl='0.15', sdY='1')
        w = z | dict(beta_gwas='0.4', beta_eqtl_aligned='0.3')
        result = summarize({1: (w, z, '10'), 2: (z, z, '11')}, ['both', 'position_absent'])
        self.assertAlmostEqual(float(result[0]['gwas_abf_share']), 1 / (1 + math.exp(-1)))
        self.assertAlmostEqual(float(result[0]['sigmoid_share_given_h4']), 1 / (1 + math.exp(-2)))
        self.assertEqual(float(result[0]['transverse_abf_share']), 0.5)

    def test_published_totals(self):
        saved = list(rows(OUT / 'linc02044_coverage.tsv'))
        counts = {r['category']: int(r['n']) for r in saved}
        self.assertEqual(counts, dict(both=2601, EUR_only=605, EAS_only=7, neither=7,
                                      multi_exact=16, multi_padded=2, position_absent=10))
        self.assertEqual(sum(int(r['n']) for r in saved), 3248)
        self.assertEqual(sum(int(r['n_hm11']) for r in saved), 5)
        for col in sorted(set(saved[0]) - {'category', 'n', 'n_hm11'}):
            self.assertAlmostEqual(math.fsum(float(r[col]) for r in saved), 1, delta=1e-10)
