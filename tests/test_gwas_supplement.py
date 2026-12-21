"""Check the GWAS supplement comparison without downloading the workbook or GWAS."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_gwas_supplement import OUT, RSID, rows, selected, verify_lead


class SupplementTest(unittest.TestCase):
    def test_exact_rsid_tokens(self):
        self.assertEqual(RSID.findall('rs12 *, (rs123), xrs12, rs12a'), ['rs12', 'rs123'])

    def test_full_identifier_and_effect_allele_take_precedence_over_position(self):
        raw = dict(Variant_id='1:201885446_G/T', rsid='rs12137232',
                   effect_allele='T', other_allele='G', beta='-0.0386932')
        st4 = dict(B='202000000', C='1:201885446_G/T', D='rs12137232', E='T', F='G', G='-0.03869')
        verify_lead(raw, st4)
        for change in [dict(C='1:202000000_G/T'), dict(E='G', F='T'), dict(G='0.03869')]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                verify_lead(raw, st4 | change)

    def test_published_table_keeps_lead_frequencies_separate(self):
        missing, leads = selected()
        result = list(rows(OUT / 'gwas_supplement.tsv'))
        self.assertEqual(len(result), 39)
        self.assertEqual({(r['locus'], r['rsid']) for r in result}, missing.keys() | leads)
        for r in result:
            pair = r['locus'], r['rsid']
            self.assertEqual(r['eaf'], 'NA')
            if pair in missing:
                self.assertEqual(r['role'], 'missing')
                self.assertEqual((r['key_grch38'], int(r['missing_rank'])), missing[pair])
                self.assertEqual(r['rsid_cells'], 'NA')
            else:
                self.assertEqual(r['role'], 'lead')
                self.assertIn('ST4!D', r['rsid_cells'])
            fields = ('st2_average_info', 'st2_n_studies', 'st3_risk_allele', 'st3_raf_eur', 'st3_raf_eas')
            expected = ('0.9953', '31', 'G', '0.52', '0.19') if r['rsid'] == 'rs12137232' else ('NA',) * 5
            self.assertEqual(tuple(r[f] for f in fields), expected)
