"""Offline checks of rank, allele orientation and the same-gene eQTL control."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_candidate_peaks import rank_shared, verify_record


class CandidatePeaksTest(unittest.TestCase):
    def test_rank_counts_strictly_smaller_p_values_including_unshared_variants(self):
        gwas = {k: dict(p=p) for k, p in zip('abcd', ('1e-200', '.01', '.01', '.2'))}
        best, rank = rank_shared(gwas, {'d': '.2', 'c': '.01'})
        self.assertIs(best, gwas['c'])
        self.assertEqual(rank, 2)
        with self.assertRaisesRegex(ValueError, 'p-value mismatch'):
            rank_shared(gwas, {'c': '.2'})
        with self.assertRaisesRegex(ValueError, 'expected one'):
            rank_shared(gwas, {'b': '.01', 'c': '.01'})

    def setUp(self):
        self.row = dict(peak_key='1:10:A:G', peak_rsid='rs1', effect_allele='G', other_allele='A',
                        beta='-1', se='.1', p='1e-23', eaf='NA', hm_code='10', hm_coordinate_conversion='lo',
                        gene_id='ENSG1.2', tissue='Colon_Sigmoid', best_shared_key='1:20:C:T')
        self.gwas = dict(chromosome='1', base_pair_location='10', rsid='rs1', effect_allele='G',
                         other_allele='A', beta='-1', standard_error='.1', p_value='1e-23',
                         effect_allele_frequency='NA', hm_code='10', hm_coordinate_conversion='lo')
        self.control = dict(chromosome='chr1', position='20', ref='T', alt='C', gene_id='ENSG1')
        self.records = {('GCST90129505', '1:10:A:G'): [self.gwas],
                        ('Colon_Sigmoid', '1:10:A:G'): [],
                        ('Colon_Sigmoid', '1:20:C:T'): [self.control]}

    def fetch(self, name, key):
        return self.records[name, key]

    def test_sorted_key_does_not_set_effect_direction(self):
        verify_record(self.row, self.fetch)
        self.gwas.update(effect_allele='A', other_allele='G')
        with self.assertRaisesRegex(ValueError, 'GWAS source mismatch'):
            verify_record(self.row, self.fetch)

    def test_empty_position_requires_positive_control_for_same_gene(self):
        self.control['gene_id'] = 'ENSG2'
        with self.assertRaisesRegex(ValueError, 'positive control'):
            verify_record(self.row, self.fetch)

    def test_any_record_at_peak_contradicts_position_absence(self):
        self.records['Colon_Sigmoid', '1:10:A:G'] = [dict(gene_id='ENSG2')]
        with self.assertRaisesRegex(ValueError, 'Unexpected eQTL'):
            verify_record(self.row, self.fetch)
