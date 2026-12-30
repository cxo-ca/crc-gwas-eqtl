"""Check LINC02044 reference alignment and LD without downloading any genotypes."""
import math
import sys
import unittest
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_linc02044_ld import (MARKERS, OUT, bootstrap_ld, dosage_statistics, match_positions,
                                pair_stats, rows, sigmoid_position, sigmoid_stats)
from audit_linc02044_secondary import check_signals, compare

POSITIONS = dict(zip(MARKERS, (112903888, 112825573, 112733480), strict=True))


class LincLDTest(unittest.TestCase):
    def test_bootstrap_keeps_people_paired_and_stratum_sizes_fixed(self):
        # In each draw x must have two 0s and two 2s. The last two markers
        # have complementary dosages, so their paired r-squared difference is zero.
        x, y, z = MARKERS
        hap = {x: [0, 0, 1, 1, 0, 0, 1, 1], y: [0, 0, 0, 1, 0, 0, 1, 1]}
        hap[z] = [1 - v for v in hap[y]]
        labels = ['a', 'b', 'a', 'b']
        data = bootstrap_ld('EUR', hap, labels, 100)
        self.assertEqual(data, bootstrap_ld('EUR', hap, labels, 100))
        first, second, leads, delta = data
        self.assertAlmostEqual(float(first['p025']), 3 / math.sqrt(11))
        self.assertEqual(float(first['p975']), 1)
        self.assertEqual(float(second['p975']), -float(first['p025']))
        for field in ('estimate', 'p025', 'p975'):
            self.assertEqual(float(leads[field]), -1)
            self.assertEqual(float(delta[field]), 0)
        with self.assertRaises(ValueError):
            bootstrap_ld('EUR', hap, labels[:-1], 100)
        with self.assertRaises(ValueError):
            dosage_statistics([(0, 0, 1), (0, 1, 2)])

    def test_published_contrast_uses_retained_leads_and_dosage_correlations(self):
        ranks = {r['tissue']: r['rsid'] for r in rows(OUT / 'linc02044_precision.tsv')
                 if r['eqtl_p_rank'] == '1'}
        self.assertEqual((ranks['Colon_Sigmoid'], ranks['Colon_Transverse']), MARKERS[1:])
        point = list(rows(OUT / 'linc02044_ld.tsv'))
        saved = list(rows(OUT / 'linc02044_ld_bootstrap.tsv'))
        self.assertEqual(len(saved), 8)
        for pop, n in [('EUR', 503), ('EAS', 504)]:
            pairs = {(r['rsid1'], r['rsid2']): r for r in point if r['panel'] == pop}
            subset = [r for r in saved if r['panel'] == pop]
            self.assertCountEqual([(r['rsid1'], r['rsid2']) for r in subset if r['statistic'] == 'dosage_r'],
                                  list(pairs))
            self.assertEqual(len(subset), 4)
            for r in subset:
                self.assertEqual((int(r['n_people']), int(r['replicates'])), (n, 10000))
                a, b, c = (r['rsid' + str(i)] for i in (1, 2, 3))
                if r['statistic'] == 'dosage_r':
                    self.assertEqual(c, '')
                    self.assertEqual(r['estimate'], pairs[a, b]['dosage_r'])
                else:
                    self.assertEqual(r['statistic'], 'delta_r2')
                    self.assertEqual((a, b, c), MARKERS)
                    expected = float(pairs[a, b]['dosage_r2']) - float(pairs[a, c]['dosage_r2'])
                    self.assertAlmostEqual(float(r['estimate']), expected, delta=1.6e-9)
                    self.assertGreater(float(r['p025']), 0)
                self.assertLess(float(r['p025']), float(r['estimate']))
                self.assertGreater(float(r['p975']), float(r['estimate']))

    def test_excluded_signal_must_match_both_builds_and_qc(self):
        signals = list(rows(OUT / 'linc02044_signals.tsv'))
        raw = dict(rsid='rs2613961', chromosome='3', base_pair_location='113110314',
                   Variant_id='3:112829161_G/C', other_allele='G', effect_allele='C', hm_code='5')
        self.assertEqual(sigmoid_position([raw], signals), 112829161)
        for change in (dict(hm_code='10'), dict(base_pair_location='113110315'),
                       dict(Variant_id='3:112829161_C/G'), dict(effect_allele='T')):
            with self.assertRaises(ValueError):
                sigmoid_position([raw | change], signals)
        for change in (dict(input_status='shared'), dict(shared_eqtl_lead='rs13086367')):
            with self.assertRaises(ValueError):
                sigmoid_position([raw], [signals[0] | change, *signals[1:]])

    def test_sigmoid_counts_use_vcf_alleles_without_a_study_sign(self):
        x, y = [0, 0, 0, 1, 1, 1], [0, 0, 1, 1, 1, 1]
        result = sigmoid_stats(x, y)
        self.assertEqual(result, dict(n_GA=2, n_GG=1, n_CA=0, n_CG=3,
                                      haplotype_r2='0.500000000', dosage_r2='0.750000000'))
        flipped = sigmoid_stats([1 - v for v in x], y)
        for key in ('haplotype_r2', 'dosage_r2'):
            self.assertEqual(result[key], flipped[key])

    def test_excluded_pair_published_r2_from_counts(self):
        saved = list(rows(OUT / 'linc02044_sigmoid_ld.tsv'))
        self.assertCountEqual([r['panel'] for r in saved], ['EUR', 'EAS'])
        expected = {'EUR': (503, 391, 392, 1), 'EAS': (504, 733, 731, 4)}
        for r in saved:
            self.assertEqual((r['rsid1'], r['rsid2']), ('rs2613961', 'rs2613946'))
            self.assertEqual((r['pos1_grch37'], r['pos2_grch37']), ('112829161', '112825573'))
            ga, gg, ca, cg = (int(r['n_' + pair]) for pair in ('GA', 'GG', 'CA', 'CG'))
            n = int(r['n_people'])
            self.assertEqual((n, ca + cg, gg + cg, gg + ca), expected[r['panel']])
            self.assertEqual(ga + gg + ca + cg, 2 * n)
            r2 = (ga * cg - gg * ca) ** 2 / ((ga + gg) * (ca + cg) * (ga + ca) * (gg + cg))
            self.assertAlmostEqual(float(r['haplotype_r2']), r2, delta=5.1e-10)

    def test_phase_and_coding(self):
        # Same G dosages, but opposite phase in the double heterozygote.
        x = [0, 0, 0, 1, 1, 1]
        y = [0, 0, 1, 0, 1, 1]
        stats = pair_stats(x, y)
        self.assertAlmostEqual(float(stats['haplotype_r']), 1 / 3)
        self.assertAlmostEqual(float(stats['dosage_r']), 1)
        flipped = pair_stats(x, [1 - value for value in y])
        for kind in ('haplotype', 'dosage'):
            self.assertEqual(float(stats[kind + '_r']), -float(flipped[kind + '_r']))
            self.assertEqual(stats[kind + '_r2'], flipped[kind + '_r2'])
        for bad in ([1] * 6, y[:-1], [0, 1, 2, 0, 0, 1]):
            with self.assertRaises(ValueError):
                pair_stats(x, bad)

    def test_two_tissues_and_submitted_coordinates(self):
        fits = [r for r in rows(OUT / 'linc02044_precision.tsv') if r['rsid'] in MARKERS]
        raw = [dict(rsid=rsid, chromosome='3', base_pair_location=str(pos38),
                    Variant_id=f'3:{POSITIONS[rsid]}_A/G', effect_allele='G', other_allele='A',
                    hm_code='10') for rsid, pos38 in zip(MARKERS, (113185041, 113106726, 113014633))]
        self.assertEqual(match_positions(reversed(raw), fits), POSITIONS)
        for bad in (raw[:2], raw + [raw[1]], [raw[0] | {'Variant_id': '3:112903888_G/A'}, *raw[1:]]):
            with self.assertRaises(ValueError):
                match_positions(bad, fits)
        for field, value in [('effect_allele', 'A'), ('key', '3:1:A:G'), ('gene_id', 'other')]:
            with self.assertRaises(ValueError):
                match_positions(raw, [*fits[:-1], fits[-1] | {field: value}])

    def test_sigmoid_second_uses_t_and_checks_both_tissues(self):
        rsid = 'rs2293560'
        raw = dict(rsid=rsid, chromosome='3', base_pair_location='113019471',
                   Variant_id='3:112738318_C/T', other_allele='C', effect_allele='T', hm_code='10')
        fits = [r for r in rows(OUT / 'linc02044_precision.tsv') if r['rsid'] == rsid]
        self.assertEqual(match_positions([raw], fits, [rsid]), {rsid: 112738318})
        for i in (0, 1):
            with self.assertRaises(ValueError):
                match_positions([raw], [fits[i] | dict(effect_allele='C'), fits[1 - i]], [rsid])

    def test_stepwise_mapping_and_unreported_pairs(self):
        saved = list(rows(OUT / 'linc02044_signals.tsv'))
        hits = [(r['tissue'], r['gtex_row'], dict(rank=r['gtex_rank'], variant_id=r['variant_id']))
                for r in saved]
        ids = {r['rsid']: r['variant_id'] for r in saved}
        ids['rs2613946'] = 'chr3_113106726_A_G_b38'
        check_signals(reversed(hits), ids)
        with self.assertRaises(ValueError):
            check_signals(hits, ids | {'rs2293560': 'chr3_113019471_T_C_b38'})
        with self.assertRaises(ValueError):
            check_signals(hits[1:], ids)
        hap = {k: [0, 0, 0, 1, 1, 1] for k in ids}
        pair = tuple(sorted((ids['rs2399434'], ids['rs2293560'])))
        out = compare(dict.fromkeys(ids, 1), {'test': hap}, ids, {pair: 0.0})
        self.assertEqual({r['rsid2']: r['gtex_gene_r2'] for r in out},
                         dict(rs13086367='NA', rs2613961='NA', rs2613946='NA', rs2399434=0.0))

    def test_secondary_ld_counts_and_strand(self):
        data = list(rows(OUT / 'linc02044_secondary_ld.tsv'))
        # T copies, comparator ALT copies and joint counts in the same marker order.
        expected = {'EUR': (1006, 775, [489, 391, 392, 823], [396, 269, 270, 774]),
                    'EAS': (1008, 354, [322, 733, 731, 743], [128, 201, 198, 354])}
        partners = ['rs13086367', 'rs2613961', 'rs2613946', 'rs2399434']
        self.assertCountEqual([(r['panel'], r['rsid2']) for r in data],
                              [(p, k) for p in expected for k in partners])
        for r in data:
            n, x, totals, joint = expected[r['panel']]
            i = partners.index(r['rsid2'])
            y = totals[i]
            self.assertEqual((r['rsid1'], r['alt1'], r['alt2']), ('rs2293560', 'T', 'C' if i == 1 else 'G'))
            a, b, c, d = (int(r['n_' + s]) for s in ('00', '01', '10', '11'))
            self.assertEqual((a + b + c + d, c + d, b + d, d), (n, x, y, joint[i]))
            phi = (d * n - x * y) / math.sqrt(x * (n - x) * y * (n - y))
            self.assertAlmostEqual(float(r['haplotype_r2']), phi**2, delta=5.1e-10)
            self.assertEqual(r['gtex_gene_r2'], '0.663576' if i == 3 else 'NA')
            if i == 1:
                self.assertEqual((r['haplotype_r'], r['dosage_r']), ('NA', 'NA'))
            else:
                self.assertAlmostEqual(float(r['haplotype_r']), phi, delta=5.1e-10)
                self.assertAlmostEqual(float(r['dosage_r2']), float(r['dosage_r'])**2, delta=1.5e-9)

    def test_published_counts_and_correlations(self):
        saved = list(rows(OUT / 'linc02044_ld.tsv'))
        counts = {'EUR': (489, 392, 823), 'EAS': (322, 731, 743)}
        self.assertCountEqual([(r['panel'], r['rsid1'], r['rsid2']) for r in saved],
                              [(p, a, b) for p in counts for a, b in combinations(MARKERS, 2)])
        for r in saved:
            pop, x, y = r['panel'], r['rsid1'], r['rsid2']
            expected = dict(zip(MARKERS, counts[pop]))
            self.assertEqual((int(r['pos1_grch37']), int(r['pos2_grch37'])), (POSITIONS[x], POSITIONS[y]))
            aa, ag, ga, gg = [int(r['n_' + pair]) for pair in ('AA', 'AG', 'GA', 'GG')]
            self.assertEqual(int(r['n_people']), {'EUR': 503, 'EAS': 504}[pop])
            self.assertEqual(aa + ag + ga + gg, 2 * int(r['n_people']))
            self.assertEqual((ga + gg, ag + gg), (expected[x], expected[y]))
            phi = (aa * gg - ag * ga) / math.sqrt((aa + ag) * (ga + gg) * (aa + ga) * (ag + gg))
            self.assertAlmostEqual(float(r['haplotype_r']), phi, delta=5.1e-10)
            self.assertAlmostEqual(float(r['haplotype_r2']), phi ** 2, delta=5.1e-10)
            self.assertAlmostEqual(float(r['dosage_r2']), float(r['dosage_r']) ** 2, delta=1.5e-9)
