"""Offline checks for GTEx stepwise signals and the marginal coloc variant set."""
import gzip
import io
import math
import sys
import tarfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_linc02044_signals import (ARCHIVE, GENE, OUT, TISSUES, audit, ld_pairs, rows,
                                     signal_coverage, signals)


def example_archive(rank):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode='w') as tar:
        for tissue in TISSUES:
            data = gzip.compress(('gene_id\tvariant_id\trank\nother\tv1\t1\n'
                                  f'{GENE}\tv2\t1\n{GENE}\tv3\t{rank}\n').encode())
            entry = tarfile.TarInfo(f'{ARCHIVE}/{tissue}.v8.independent_eqtls.txt.gz')
            entry.size = len(data)
            tar.addfile(entry, io.BytesIO(data))
    return buf.getvalue()


def response(*pairs):
    return dict(paging_info=dict(numberOfPages=1, page=0, totalNumberOfItems=len(pairs)), data=pairs)


class LincSignalsTest(unittest.TestCase):
    def test_stepwise_rows_and_ranks(self):
        got = [(t, i, r['rank']) for t, i, r in signals(example_archive(2))]
        self.assertEqual(got, [(t, i, str(i - 1)) for t in TISSUES for i in (2, 3)])
        with self.assertRaises(ValueError):
            list(signals(example_archive(1)))

    def test_ld_pairs_are_unordered_and_complete(self):
        self.assertEqual(ld_pairs(response(('b,a', 0.8))), {('a', 'b'): 0.8})
        partial = response(('a,b', 0.3))
        partial['paging_info']['numberOfPages'] = 2
        for invalid in (partial, response(('b,a', 0.3), ('a,b', 0.3)),
                        response(('a,a', 1)), response(('a,b', 1.1))):
            with self.assertRaises(ValueError):
                ld_pairs(invalid)

    def test_reported_zero_overlap_self_and_missing_are_distinct(self):
        fit = dict(beta_gwas='0', se_gwas='0.2', beta_eqtl_aligned='0', se_eqtl='0.15', sdY='1')
        data = dict.fromkeys('abcdef', fit)
        data['f'] = fit | dict(beta_eqtl_aligned='0.3')
        hits = [dict(gtex_rank='2', variant_id='b', rsid='rs2'),
                dict(gtex_rank='1', variant_id='a', rsid='rs1')]
        pairs = ld_pairs(response(('a,b', 0.2), ('c,a', 0), ('b,d', 0.9),
                                  ('e,a', 0.1), ('b,e', 0.5), ('a,outside', 1)))
        got = {r['group']: r for r in signal_coverage(TISSUES[0], data, hits, pairs)}
        self.assertEqual(set(got), {'rank1_self', 'rank2_self', 'rank1_only', 'rank2_only',
                                    'both', 'neither'})
        for name, r in got.items():
            self.assertEqual((r['n'], r['between_r2'], r['rank1_rsid']), (1, 0.2, 'rs1'))
            expected = (math.e if name == 'neither' else 1) / (5 + math.e)
            self.assertAlmostEqual(float(r['eqtl_abf_share']), expected)
            self.assertAlmostEqual(float(r['share_given_h4']), expected)
            self.assertAlmostEqual(float(r['gwas_abf_share']), 1 / 6)

    def test_published_pair_groups_and_signal_weights(self):
        table = list(rows(OUT / 'linc02044_gtex_ld_coverage.tsv'))
        precision = list(rows(OUT / 'linc02044_precision.tsv'))
        self.assertEqual(len(table), 12)
        for t, counts in zip(TISSUES, [(0, 1, 173, 123, 2951), (1, 1, 125, 155, 2966)], strict=True):
            group = {r['group']: r for r in table if r['tissue'] == t}
            labels = ('rank1_self', 'rank2_self', 'rank1_only', 'rank2_only', 'neither')
            self.assertEqual(tuple(int(group[k]['n']) for k in labels), counts)
            self.assertEqual(group['both']['n'], '0')
            self.assertTrue(all(r['between_r2'] == 'NA' for r in group.values()))
            for key in ('eqtl_abf_share', 'gwas_abf_share', 'share_given_h4'):
                self.assertAlmostEqual(math.fsum(float(r[key]) for r in group.values()), 1, delta=1e-10)
            for rank in ('rank1', 'rank2'):
                r = group[rank + '_self']
                if r['n'] == '1':
                    hit, = [x for x in precision if x['rsid'] == r[rank + '_rsid'] and x['tissue'] == t]
                    self.assertAlmostEqual(float(r['eqtl_abf_share']), float(hit['eqtl_abf_share']))
                    self.assertAlmostEqual(float(r['share_given_h4']), float(hit['snp_pp_given_h4']))

    def test_project_rows_against_four_gtex_records(self):
        # Only fields from the stepwise release are supplied to the join.
        saved = list(rows(OUT / 'linc02044_signals.tsv'))
        self.assertEqual([(r['tissue'], int(r['gtex_row']), r['rsid']) for r in saved], [
            (TISSUES[0], 2681, 'rs2613961'), (TISSUES[0], 2682, 'rs2293560'),
            (TISSUES[1], 3063, 'rs2399434'), (TISSUES[1], 3064, 'rs13086367')])
        fields = ('rank', 'num_var', 'slope', 'slope_se', 'pval_nominal')
        official = [(r['tissue'], int(r['gtex_row']), dict(variant_id=r['variant_id'],
                     **{k: r['gtex_' + k] for k in fields})) for r in saved]
        ld = ld_pairs(response(('chr3_113110314_G_C_b38,chr3_113106726_A_G_b38', 0.988591),
                               ('chr3_113014633_A_G_b38,chr3_113019471_C_T_b38', 0.663576)))
        got, coverage, by_signal = audit(official, ld)
        sigmoid = {r['group']: r for r in by_signal if r['tissue'] == TISSUES[0]}
        self.assertEqual(sigmoid['rank1_self']['n'], 0)
        self.assertEqual(sigmoid['rank1_only']['n'], 1)
        self.assertEqual(sigmoid['rank2_only']['n'], 1)
        self.assertEqual(sigmoid['neither']['n'], 3245)
        self.assertEqual(coverage, dict(ld_variants=4, ld_pairs=2, input_variants=3248,
                                        input_pairs=5273128, matched_variants=3, matched_pairs=1))
        self.assertEqual([{k: str(v) for k, v in r.items()} for r in got], saved)
        self.assertEqual(got[0]['input_status'], 'palindromic_snp')
        self.assertEqual([r['shared_eqtl_rank'] for r in got], ['NA', 21, 1, 2])
        self.assertEqual([r['gtex_r2_to_lead'] for r in got], [0.988591, 'NA', 'NA', 'NA'])
        self.assertEqual([r['rsid'] for r in got if r['rsid'] == r['h4_rsid']], ['rs13086367'])
