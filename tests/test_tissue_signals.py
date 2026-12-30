"""Check the published tissue comparison against the aligned inputs, including the non-hit."""
import hashlib
import math
import statistics
import sys
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from report_real_coloc import group, independent_posteriors, labf, logsum, rows, sha


class TissueSignalsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fits = defaultdict(list)
        for row in rows(ROOT / 'results/followup/tissue_signals.tsv'):
            cls.fits[group(row)].append(row)
        cls.inputs = defaultdict(list)
        path = 'data/processed/harmonization/shared.aligned.tsv.gz'
        manifest = ROOT / 'results/coloc/20260923_094957_real/input_sha256.tsv'
        if sha(ROOT / path) != next(r['sha256'] for r in rows(manifest) if r['path'] == path):
            raise ValueError('Aligned input differs from the September analysis')
        for row in rows(ROOT / path):
            if group(row) in cls.fits:
                cls.inputs[group(row)].append(row)

    def test_same_gwas_rows_across_paired_tissues(self):
        paired = {}
        for key, fits in self.fits.items():
            name = fits[0]['gene_symbol']
            variants = {r['key']: tuple(r[f] for f in ('effect_allele', 'other_allele', 'beta_gwas',
                        'se_gwas', 'p_gwas', 'gwas_source_row')) for r in self.inputs[key]}
            self.assertEqual(len(variants), len(self.inputs[key]))
            self.assertEqual(len(variants), {'LINC02044': 3248, 'ACTR1B': 1100, 'LMOD1': 2594}[name])
            self.assertEqual(variants, paired.setdefault(name, variants))

    def test_posterior_and_conditional_snp_rank(self):
        for key, fits in self.fits.items():
            data = self.inputs[key]
            g = [labf(float(r['beta_gwas']), float(r['se_gwas']), 0.2) for r in data]
            e = [labf(float(r['beta_eqtl_aligned']), float(r['se_eqtl']), 0.15 * float(r['sdY']))
                 for r in data]
            joint = [a + b for a, b in zip(g, e)]
            stats = logsum(g), logsum(e), logsum(joint)
            best = data[joint.index(max(joint))]
            rank = 1 + sum(float(r['p_eqtl']) < float(best['p_eqtl']) for r in data)
            self.assertEqual(sorted(float(r['p12']) for r in fits), [1e-6, 1e-5, 1e-4])
            for r in fits:
                self.assertEqual(int(r['nsnps']), len(data))
                self.assertEqual(r['h4_rsid'], best['gwas_rsids'])
                self.assertEqual(r['effect_allele'], best['effect_allele'])
                self.assertEqual(float(r['beta_eqtl']), float(best['beta_eqtl_aligned']))
                self.assertEqual(int(r['eqtl_p_rank']), rank)
                self.assertAlmostEqual(float(r['snp_pp_given_h4']), math.exp(max(joint) - stats[2]), delta=1e-10)
                pp = independent_posteriors(stats, 1e-4, 1e-4, float(r['p12']))
                for i, expected in enumerate(pp):
                    self.assertAlmostEqual(float(r[f'PP_H{i}']), expected, delta=1e-10)

    def test_linc_expression_samples_and_called_allele_counts(self):
        directory = ROOT / 'data/processed/acquisition'
        source = directory / 'eqtl.regional.tsv.gz'
        meta = directory / 'gtex_expression_sdY.tsv'
        manifest = ROOT / 'results/coloc/20260923_094957_real/input_sha256.tsv'
        digests = {ROOT / r['path']: r['sha256'] for r in rows(manifest)}
        self.assertEqual(sha(source), digests[source])
        self.assertEqual(hashlib.sha256(meta.read_bytes().replace(b'\r\n', b'\n')).hexdigest(), digests[meta])
        wanted = {int(r['eqtl_source_row']): r for key, fits in self.fits.items()
                  if fits[0]['gene_symbol'] == 'LINC02044' for r in self.inputs[key]}
        self.assertEqual(len(wanted), 2 * 3248)
        counts = defaultdict(list)
        for i, r in enumerate(rows(source), start=1):
            if i not in wanted:
                continue
            aligned = wanted.pop(i)
            self.assertEqual((group(r), r['source_variant']), (group(aligned), aligned['eqtl_source_variant']))
            self.assertEqual(float(r['se']), float(aligned['se_eqtl']))
            counts[r['tissue']].append(int(r['an']))
            if r['source_rsid'] in ('rs13086367', 'rs2613946', 'rs2399434', 'rs2293560'):
                self.assertEqual(int(r['an']), 636 if r['tissue'] == 'Colon_Sigmoid' else 736)
            if not wanted:
                break
        self.assertFalse(wanted)
        self.assertEqual({k: (min(v), max(v)) for k, v in counts.items()},
                         {'Colon_Sigmoid': (554, 636), 'Colon_Transverse': (626, 736)})

    def test_linc_precision_and_trait_weights(self):
        saved = list(rows(ROOT / 'results/followup/linc02044_precision.tsv'))
        self.assertEqual(len(saved), 8)
        meta = list(rows(ROOT / 'data/processed/acquisition/gtex_expression_sdY.tsv'))
        paired = {}
        for key, fits in self.fits.items():
            if fits[0]['gene_symbol'] != 'LINC02044':
                continue
            data = self.inputs[key]
            source, = [r for r in meta if (r['gene_id'], r['tissue']) == key[1:]]
            paired[key[2]] = {r['key']: float(r['se_eqtl']) for r in data}
            by_id = {r['gwas_rsids']: r for r in data}
            markers = [r for r in saved if group(r) == key]
            self.assertCountEqual([r['rsid'] for r in markers],
                                  ['rs13086367', 'rs2613946', 'rs2399434', 'rs2293560'])
            g = {r['key']: math.exp(labf(float(r['beta_gwas']), float(r['se_gwas']), 0.2)) for r in data}
            e = {r['key']: math.exp(labf(float(r['beta_eqtl_aligned']), float(r['se_eqtl']),
                                         0.15 * float(source['sdY']))) for r in data}
            joint = math.fsum(g[k] * e[k] for k in g)
            sum_g, sum_e = math.fsum(g.values()), math.fsum(e.values())
            total = sum_g * sum_e
            for r in markers:
                row = by_id[r['rsid']]
                k = row['key']
                self.assertEqual((r['key'], r['effect_allele'], r['rsid']),
                                 (k, row['effect_allele'], row['eqtl_rsids']))
                self.assertEqual(int(r['n_shared']), len(data))
                self.assertEqual(r['expression_n'], source['n'])
                self.assertAlmostEqual(float(r['sdY']), float(source['sdY']), delta=1e-14)
                self.assertEqual(float(r['beta_eqtl']), float(row['beta_eqtl_aligned']))
                for field in ('se_eqtl', 'p_eqtl'):
                    self.assertEqual(float(r[field]), float(row[field]))
                for trait in ('gwas', 'eqtl'):
                    p = 'p_' + trait
                    rank = 1 + sum(float(x[p]) < float(row[p]) for x in data)
                    self.assertEqual(int(r[trait + '_p_rank']), rank)
                for field, expected in [('gwas_abf_share', g[k] / sum_g),
                                        ('eqtl_abf_share', e[k] / sum_e),
                                        ('sum_products', joint / total),
                                        ('snp_pp_given_h4', g[k] * e[k] / joint)]:
                    self.assertTrue(math.isclose(float(r[field]), expected, rel_tol=1e-10), field)
            for fit in fits:
                odds = float(fit['p12']) / 1e-8 * joint / (total - joint)
                self.assertTrue(math.isclose(odds, float(fit['PP_H4']) / float(fit['PP_H3']), rel_tol=1e-10))
        s, t = paired['Colon_Sigmoid'], paired['Colon_Transverse']
        self.assertEqual(sum(s[k] > t[k] for k in s), 3109)
        self.assertAlmostEqual(statistics.median(s[k] / t[k] for k in s), 1.126768, places=6)

    def test_sigmoid_is_retained_even_when_h4_is_below_threshold(self):
        passed = {(fits[0]['gene_symbol'], key[2]): sum(float(r['PP_H4']) >= 0.8 for r in fits)
                  for key, fits in self.fits.items()}
        self.assertEqual(len(self.fits), 5)
        self.assertEqual(passed, {('LINC02044', 'Colon_Sigmoid'): 0, ('LINC02044', 'Colon_Transverse'): 3,
                                  ('ACTR1B', 'Colon_Sigmoid'): 3, ('ACTR1B', 'Colon_Transverse'): 3,
                                  ('LMOD1', 'Colon_Sigmoid'): 3})
