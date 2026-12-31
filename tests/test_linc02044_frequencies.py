"""Offline checks of tissue frequencies and the chromosome-level LD constraint."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_linc02044_frequencies import (ALLELES, OUT, TISSUES, haplotype_bound, panel_frequency,
                                        rows, study_rows, tissue_rows, tissue_sizes)


class FrequencyTests(unittest.TestCase):
    def test_panel_minor_can_be_ref_or_alt(self):
        self.assertEqual(panel_frequency([0, 0, 0, 1], 'CT'), ('T', 0.25))
        self.assertEqual(panel_frequency([1, 1, 1, 0], 'CT'), ('C', 0.25))
        self.assertEqual(panel_frequency([0, 1], 'CT'), ('NA', 0.5))
        with self.assertRaises(ValueError):
            panel_frequency([1, 1], 'CT')

    def test_missing_duplicate_misaligned_and_incomplete_calls_fail(self):
        r = dict(source_rsid='rs2293560', tissue=TISSUES[0], source_variant='chr3_113019471_C_T',
                 build='GRCh38', chr='3', pos='113019471', other_allele='C', effect_allele='T',
                 maf='0.245283', an='636')
        ids = {'rs2293560': r['source_variant'] + '_b38'}
        sizes = {TISSUES[0]: 318}
        self.assertEqual(tissue_rows([(1, r)], ids, sizes)[TISSUES[0], 'rs2293560']['gtex_an'], 636)
        for bad in ([], [(1, r), (2, r)]):
            with self.assertRaises(ValueError):
                tissue_rows(bad, ids, sizes)
        for change in (dict(an='634'), dict(maf='0.76'), dict(maf='nan'), dict(maf='0'),
                       dict(pos='112738318'), dict(other_allele='T', effect_allele='C')):
            with self.assertRaises(ValueError):
                tissue_rows([(1, r | change)], ids, sizes)

    def test_frequency_ceiling_matches_enumeration_in_small_samples(self):
        # Inspect every possible joint count, including both orientations of the second allele.
        for a, b, n in [(1, 2, 8), (2, 2, 8), (3, 5, 12), (4, 6, 12)]:
            data = {('test', 'rs2293560'): dict(gtex_maf=a / n),
                    ('test', 'rs2399434'): dict(gtex_maf=b / n)}
            bound = haplotype_bound(data, 'test')
            for y in (b, n - b):
                expected = max((n * c - a * y)**2 / (a * (n - a) * y * (n - y))
                               for c in range(max(0, a + y - n), min(a, y) + 1))
                self.assertAlmostEqual(float(bound['max_haplotype_r2']), expected, delta=5.1e-10)

    def test_outputs_against_baseline_and_independent_counts(self):
        frequencies = list(rows(OUT / 'linc02044_frequencies.tsv'))
        ids = {r['rsid']: r['variant_id'] for r in frequencies}
        self.assertEqual(set(ids), set(ALLELES))
        source = tissue_rows(study_rows('acquisition/eqtl.regional'), ids, tissue_sizes())
        self.assertCountEqual([(r['tissue'], r['rsid']) for r in frequencies], list(source))
        ref = {}
        for r in rows(OUT / 'linc02044_secondary_ld.tsv'):
            n = 2 * int(r['n_people'])
            for suffix, single in [('1', 'n_10'), ('2', 'n_01')]:
                ref[r['panel'], r['rsid' + suffix]] = (n, int(r[single]) + int(r['n_11']))
        for r in frequencies:
            k = r['rsid']
            for field, value in source[r['tissue'], k].items():
                self.assertEqual(r[field], str(value))
            for pop in ('EUR', 'EAS'):
                n, alt = ref[pop, k]
                maf = min(alt, n - alt) / n
                self.assertEqual(int(r[pop + '_an']), n)
                self.assertEqual(r[pop + '_minor'], ALLELES[k][int(alt < n - alt)])
                self.assertAlmostEqual(float(r[pop + '_maf']), maf, delta=5.1e-10)
                gap = 100 * abs(float(r['gtex_maf']) - maf)
                self.assertAlmostEqual(float(r[pop + '_gap_pp']), gap, delta=5.1e-7)
        bounds = list(rows(OUT / 'linc02044_r2_bounds.tsv'))
        self.assertCountEqual([r['tissue'] for r in bounds], TISSUES)
        for r in bounds:
            self.assertEqual((r['rsid1'], r['rsid2']), ('rs2293560', 'rs2399434'))
            for i in ('1', '2'):
                self.assertEqual(r['maf' + i], source[r['tissue'], r['rsid' + i]]['gtex_maf'])
            p, q = sorted([float(r['maf1']), float(r['maf2'])])
            expected = p * (1 - q) / (q * (1 - p))
            self.assertAlmostEqual(float(r['max_haplotype_r2']), expected, delta=5.1e-10)
