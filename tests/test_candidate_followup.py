"""Temporary-fixture checks for the offline follow-up evidence join."""
import copy
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEST_DIRECTORY = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'scripts'))
import build_candidate_followup as followup


def group(gene, symbol, tissue, tier=followup.SELECTED_TIER, rsids='rs1;rs2'):
    row = dict.fromkeys(followup.GROUP_FIELDS, '')
    row.update(locus='L1', gene_id=gene, gene_symbol=symbol, tissue=tissue,
        n_shared='100', PP_H0_baseline='.02', PP_H1_baseline='.02', PP_H2_baseline='.02',
        PP_H3_baseline='.04', PP_H4_baseline='.9', PP_H4_min='.85', PP_H4_max='.95',
        category='preserved_category', fraction_gwas_shared='.5', fraction_eqtl_shared='.8',
        covered_bins_of_10='9', missing_region_leads='rs77', strongest_clean_gwas_key='1:99:A:C',
        strongest_clean_gwas_p='1e-100', strongest_clean_gwas_in_shared='False',
        strongest_clean_eqtl_key='1:100:A:C', strongest_clean_eqtl_p='1e-20',
        strongest_clean_eqtl_in_shared='True', prior_adjusted='False', plot='locus_001.png',
        evidence_tier=tier, gwas_peak_absence_reason='position_absent_from_imported_source',
        review_flags='missing_strongest_gwas;region_lead_missing', representative_key='1:100:A:C',
        representative_rsids=rsids, effect_allele='A', other_allele='C', beta_gwas='.2',
        beta_eqtl_aligned='-.3', representative_snp_pp_given_H4='.7',
        representative_direction='discordant')
    return row


def candidate(children):
    best = children[0]
    row = dict.fromkeys(followup.CANDIDATE_FIELDS, '')
    row.update(gene_id=best['gene_id'], gene_symbol=best['gene_symbol'], evidence_tier=best['evidence_tier'],
        classification='preserved_classification', target_tissues=';'.join(sorted(g['tissue'] for g in children)),
        analyzed_groups=str(len(children)),
        prior_stable_tissues=';'.join(sorted(g['tissue'] for g in children if g['evidence_tier'] == followup.SELECTED_TIER)),
        baseline_supported_tissues=';'.join(sorted(g['tissue'] for g in children if g['evidence_tier'] in followup.TIERS[:2])),
        representative_tissue=best['tissue'], representative_locus=best['locus'],
        representative_PP_H4_baseline=best['PP_H4_baseline'], representative_PP_H4_min=best['PP_H4_min'],
        representative_PP_H4_max=best['PP_H4_max'], representative_PP_H3=best['PP_H3_baseline'],
        representative_key=best['representative_key'], representative_rsids=best['representative_rsids'],
        representative_effect_allele=best['effect_allele'], representative_other_allele=best['other_allele'],
        representative_beta_gwas=best['beta_gwas'], representative_beta_eqtl=best['beta_eqtl_aligned'],
        representative_snp_pp_given_H4=best['representative_snp_pp_given_H4'],
        representative_direction=best['representative_direction'], supported_groups_direction_discordant='False',
        representative_n_shared=best['n_shared'], representative_fraction_eqtl_shared=best['fraction_eqtl_shared'],
        representative_peak_absence_reason=best['gwas_peak_absence_reason'], review_flags=best['review_flags'],
        initial_lead_variants='1', interpretation='conditional_exploratory_evidence_not_causal_gene_confirmation')
    return row


def fixture():
    # Same stable ID, different exact versions and symbols: never join by the prefix.
    one = [group('ENSG1.1', 'ONE', 'Sigmoid'), group('ENSG1.1', 'ONE', 'Transverse')]
    two = [group('ENSG1.2', 'TWO', 'Sigmoid', rsids='rs9'),
           group('ENSG1.2', 'TWO', 'Transverse', followup.TIERS[1], rsids='rs9')]
    other = [group('ENSG3.1', 'OTHER', 'Sigmoid', followup.TIERS[1])]
    papers = []
    for symbol, leads in (('ONE', 'rs20;rs2'), ('TWO', '')):
        papers.append(dict(gene_symbol=symbol, paper_status='reviewed' if leads else 'not_in_selected_table',
            paper_table='Table 1' if leads else '', paper_lead_rsids=leads,
            paper_evidence='Curated table scope only' if leads else '', source_url='https://example.org/paper',
            doi='10.0000/example', scope_note='Shared source study; no independence claim'))
    return [candidate(one), candidate(two), candidate(other)], one + two + other, papers


def write_inputs(root, tables):
    for relative, fields, rows in zip(followup.INPUTS,
            (followup.CANDIDATE_FIELDS, followup.GROUP_FIELDS, followup.PAPER_FIELDS), tables):
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(followup.tsv_text(rows, fields), encoding='utf-8', newline='')


def read_rows(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def snapshot(folder):
    return {path.relative_to(folder).as_posix(): path.read_bytes()
            for path in folder.rglob('*') if path.is_file()}


class CandidateFollowupTests(unittest.TestCase):
    def test_shuffled_join_exact_versions_aliases_and_preserved_groups(self):
        with tempfile.TemporaryDirectory(dir=TEST_DIRECTORY) as directory:
            root = Path(directory)
            genes, groups, papers = fixture()
            tables = ([genes[2], genes[1], genes[0]], list(reversed(groups)), list(reversed(papers)))
            write_inputs(root, tables)
            inputs_before = snapshot(root)
            summary = followup.build(root)
            self.assertEqual(summary['counts'], dict(source_candidates=3, source_groups=5,
                curated_genes=2, selected_genes=2, selected_groups=3))
            review = read_rows(root / 'results/followup/candidate_review.tsv')
            self.assertEqual([row['gene_id'] for row in review], ['ENSG1.1', 'ENSG1.2'])
            self.assertEqual([row['prior_stable_group_count'] for row in review], ['2', '1'])
            self.assertEqual(review[0]['paper_representative_rsid_overlap'], 'True')
            self.assertEqual(review[0]['paper_representative_rsids_shared'], 'rs2')
            self.assertEqual(review[1]['paper_representative_rsid_overlap'], 'False')
            self.assertEqual(review[1]['paper_representative_rsids_shared'], '')
            selected_groups = read_rows(root / 'results/followup/group_review.tsv')
            expected_groups = sorted((g for g in groups if g['evidence_tier'] == followup.SELECTED_TIER),
                key=lambda g: (g['gene_symbol'], g['gene_id'], g['locus'], g['tissue']))
            self.assertEqual(selected_groups, expected_groups)  # every group field survives unchanged
            for relative, content in inputs_before.items():
                self.assertEqual((root / relative).read_bytes(), content)
            for record in summary['inputs']:
                self.assertEqual(record['sha256'], hashlib.sha256(inputs_before[record['path']]).hexdigest())
            self.assertIn('not independent replication', summary['caution'])
            self.assertIn('not evidence of novelty', summary['caution'])
            self.assertEqual(json.loads((root / 'results/followup/summary.json').read_text())['schema_version'], 1)

    def test_reruns_are_deterministic_and_input_order_does_not_change_reviews(self):
        with tempfile.TemporaryDirectory(dir=TEST_DIRECTORY) as directory:
            root = Path(directory)
            tables = fixture()
            write_inputs(root, tables)
            followup.build(root)
            first = snapshot(root / 'results/followup')
            followup.build(root)
            self.assertEqual(first, snapshot(root / 'results/followup'))
            write_inputs(root, [list(reversed(rows)) for rows in tables])
            followup.build(root)
            reordered = snapshot(root / 'results/followup')
            for name in ('candidate_review.tsv', 'group_review.tsv'):
                self.assertEqual(first[name], reordered[name])
            self.assertNotEqual(first['summary.json'], reordered['summary.json'])  # input byte hashes changed

    def test_invalid_inputs_fail_before_writing_or_replacing_outputs(self):
        def change(table, row, field, value):
            return lambda tables: tables[table][row].__setitem__(field, value)
        cases = [
            ('duplicate candidate', lambda t: t[0].append(dict(t[0][0]))),
            ('duplicate group', lambda t: t[1].append(dict(t[1][0]))),
            ('duplicate curation', lambda t: t[2].append(dict(t[2][0]))),
            ('missing curation', lambda t: t[2].pop()),
            ('orphan curation', lambda t: t[2].append(dict(t[2][0], gene_symbol='UNSELECTED'))),
            ('orphan versioned gene', change(1, 0, 'gene_id', 'ENSG1.9')),
            ('mismatched group symbol', change(1, 0, 'gene_symbol', 'TWO')),
            ('missing selected group', lambda t: t[1].pop(1)),
            ('nonfinite posterior', change(1, 0, 'PP_H4_baseline', 'nan')),
            ('nonfinite effect', change(1, 0, 'beta_eqtl_aligned', 'inf')),
            ('nonfinite parent posterior', change(0, 0, 'representative_PP_H4_baseline', 'nan')),
            ('probability outside range', change(1, 0, 'fraction_eqtl_shared', '1.1')),
            ('unnormalized probabilities', change(1, 0, 'PP_H1_baseline', '.5')),
            ('reversed prior range', change(1, 0, 'PP_H4_min', '.99')),
            ('invalid shared count', change(1, 0, 'n_shared', '-1')),
            ('wrong analyzed count', change(0, 0, 'analyzed_groups', '3')),
            ('wrong tissue summary', change(0, 0, 'prior_stable_tissues', 'Sigmoid')),
            ('wrong representative SNP', change(0, 0, 'representative_key', '1:999:A:C')),
            ('wrong direction', change(1, 0, 'representative_direction', 'concordant')),
            ('missing provenance', change(2, 0, 'source_url', '')),
        ]
        for label, mutate in cases:
            with self.subTest(case=label), tempfile.TemporaryDirectory(dir=TEST_DIRECTORY) as directory:
                root = Path(directory)
                original = fixture()
                bad = copy.deepcopy(original)
                mutate(bad)
                write_inputs(root, bad)
                before = snapshot(root)
                with self.assertRaises(ValueError):
                    followup.build(root)
                self.assertFalse((root / 'results/followup').exists())
                self.assertEqual(before, snapshot(root))
                write_inputs(root, original)
                followup.build(root)
                existing = snapshot(root / 'results/followup')
                write_inputs(root, bad)
                with self.assertRaises(ValueError):
                    followup.build(root)
                self.assertEqual(existing, snapshot(root / 'results/followup'))

    def test_header_and_row_shape_errors_are_clear(self):
        variants = ('duplicate header', 'missing column', 'truncated row')
        for variant in variants:
            with self.subTest(case=variant), tempfile.TemporaryDirectory(dir=TEST_DIRECTORY) as directory:
                root = Path(directory)
                write_inputs(root, fixture())
                path = root / followup.INPUTS[0]
                lines = path.read_text(encoding='utf-8').splitlines()
                if variant == 'duplicate header':
                    lines[0] += '\tgene_id'
                elif variant == 'missing column':
                    lines = ['\t'.join(line.split('\t')[1:]) for line in lines]
                else:
                    lines[1] = '\t'.join(lines[1].split('\t')[:-1])
                path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
                with self.assertRaisesRegex(ValueError, 'column|field count'):
                    followup.build(root)
                self.assertFalse((root / 'results/followup').exists())

    def test_exact_alias_intersection_and_cli_root(self):
        with tempfile.TemporaryDirectory(dir=TEST_DIRECTORY) as directory:
            root = Path(directory)
            tables = fixture()
            tables[2][0]['paper_lead_rsids'] = 'rs20;rs200'  # substring overlap is not an alias match
            write_inputs(root, tables)
            command = [sys.executable, '-B', str(ROOT / 'scripts/build_candidate_followup.py'), '--root', str(root)]
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads(result.stdout)['selected_groups'], 3)
            row = read_rows(root / 'results/followup/candidate_review.tsv')[0]
            self.assertEqual(row['paper_representative_rsid_overlap'], 'False')
            self.assertEqual(row['paper_representative_rsids_shared'], '')
            (root / followup.INPUTS[2]).unlink()
            before = snapshot(root / 'results/followup')
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 2)
            self.assertIn('error:', result.stderr)
            self.assertNotIn('Traceback', result.stderr)
            self.assertEqual(before, snapshot(root / 'results/followup'))


if __name__ == '__main__':
    unittest.main()
