"""Offline checks for GTEx stepwise signals and the marginal coloc variant set."""
import gzip
import io
import sys
import tarfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_linc02044_signals import ARCHIVE, GENE, OUT, TISSUES, audit, ld_pairs, rows, signals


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
        got, coverage = audit(official, ld)
        self.assertEqual(coverage, dict(ld_variants=4, ld_pairs=2, input_variants=3248,
                                        input_pairs=5273128, matched_variants=3, matched_pairs=1))
        self.assertEqual([{k: str(v) for k, v in r.items()} for r in got], saved)
        self.assertEqual(got[0]['input_status'], 'palindromic_snp')
        self.assertEqual([r['shared_eqtl_rank'] for r in got], ['NA', 21, 1, 2])
        self.assertEqual([r['gtex_r2_to_lead'] for r in got], [0.988591, 'NA', 'NA', 'NA'])
        self.assertEqual([r['rsid'] for r in got if r['rsid'] == r['h4_rsid']], ['rs13086367'])
