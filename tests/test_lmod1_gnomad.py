"""Offline gnomAD checks including two ALT records sharing an rsID."""
import gzip
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_lmod1_gnomad import OUT, RANGES, RANKS, rows, site_rows, summarize


class GnomadTest(unittest.TestCase):
    target = dict(rank='25', key='1:100:G:T', rsid='rs12137232', other_allele='G', effect_allele='T')
    info = 'AC_nfe=0;AN_nfe=90;AF_nfe=0;AC_eas=3;AN_eas=10;AF_eas=0.3;n_alt_alleles=2;segdup'

    def record(self, alt='T', pos=100, flag='PASS', info=None):
        return ['chr1', str(pos), 'rs12137232', 'G', alt, '.', flag, info or self.info]

    def test_split_site_and_flanks(self):
        records = [self.record(pos=99), self.record('A'), self.record(), self.record(pos=101)]
        block = gzip.compress(('partial\n' + '\n'.join('\t'.join(r) for r in records) + '\npartial').encode())
        result = summarize(self.target, 100, site_rows(block, 100))
        self.assertEqual((result['rows_at_pos'], result['effect_alt'], result['nfe_ac']), (2, 'T', 0))
        self.assertEqual((result['eas_eaf'], result['segdup'], result['lcr']), ('0.30000000', 1, 0))
        with self.assertRaisesRegex(ValueError, 'Incomplete'):
            site_rows(block, 101)

    def test_missing_filtered_ambiguous_and_invalid_are_not_zero_counts(self):
        for records in ([], [self.record('A')], [self.record(), self.record()],
                        [self.record(flag='AC0')], [self.record(flag='AS_VQSR')],
                        [self.record(info=self.info.replace('AN_nfe=90', 'AN_nfe=0'))],
                        [self.record(info=self.info.replace('AC_eas=3', 'AC_eas=4'))]):
            with self.subTest(records=records), self.assertRaises(ValueError):
                summarize(self.target, 100, records)

    def test_preserved_targets_and_summary(self):
        saved = list(rows(OUT / 'lmod1_gnomad.tsv'))
        coverage = {r['rank']: r for r in rows(OUT / 'lmod1_coverage.tsv')}
        self.assertEqual([int(r['rank']) for r in saved], RANKS)
        for r, interval in zip(saved, rows(RANGES), strict=True):
            t = coverage[r['rank']]
            self.assertEqual((r['rank'], r['pos_grch38']), (interval['rank'], interval['pos_grch38']))
            self.assertEqual(r['pos_grch38'], t['key'].split(':')[1])
            self.assertEqual((r['rsid'], r['ref'], r['effect_alt'], r['filter']),
                             (t['rsid'], t['other_allele'], t['effect_allele'], 'PASS'))
        for group, observed, peak in [('nfe', 13, 10), ('eas', 22, 16)]:
            frequencies = [int(r[group + '_ac']) / int(r[group + '_an']) for r in saved]
            for r, af in zip(saved, frequencies):
                self.assertAlmostEqual(float(r[group + '_eaf']), af, delta=5.1e-9)
            self.assertEqual(sum(af > 0 for af in frequencies[:24]), observed)
            self.assertEqual(frequencies.index(max(frequencies[:24])) + 1, peak)
            self.assertLess(max(frequencies[:24]), 0.01)
            self.assertGreater(min(frequencies[24:]), 0.44)
        self.assertEqual([int(r['rank']) for r in saved if r['segdup'] == '1'], [1, 3, 12, 14, 16, 17])
        self.assertEqual([int(r['rank']) for r in saved if r['lcr'] == '1'], [4, 17, 22])
