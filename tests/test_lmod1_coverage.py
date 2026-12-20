"""Offline regression checks for the stages of the LMOD1 coverage audit."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_lmod1_coverage import classify


class CoverageTest(unittest.TestCase):
    def test_position_allele_and_gene_are_distinct_checks(self):
        self.assertEqual(classify(0, 0, 0, 0, 0, 0), 'position_absent')
        self.assertEqual(classify(40, 0, 0, 0, 0, 0), 'other_alleles')
        self.assertEqual(classify(2, 1, 0, 0, 0, 0), 'other_gene')

    def test_qc_and_shared_require_an_exact_target(self):
        self.assertEqual(classify(5, 3, 1, 1, 0, 0), 'not_in_clean_eqtl')
        self.assertEqual(classify(5, 3, 1, 1, 1, 1), 'shared')

    def test_pipeline_losses_are_not_silently_counted_as_source_absence(self):
        for counts in [(1, 1, 1, 0, 0, 0), (1, 1, 1, 1, 1, 0), (0, 0, 0, 1, 1, 1)]:
            with self.subTest(counts=counts), self.assertRaisesRegex(ValueError, 'Inconsistent'):
                classify(*counts)
