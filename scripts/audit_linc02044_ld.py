"""Compare LINC02044 markers and check tagging of the excluded sigmoid signal."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from random import Random
from statistics import correlation, quantiles

from acquire_regional_sumstats import RAW
from audit_candidate_peaks import DATA, OUT, unique
from audit_lmod1_coverage import GWAS, source_rows
from audit_lmod1_reference import (BASE, effect_counts, populations, reference_rows,
                                   sample_panel, verified_range)
from audit_previous_stages import variant
from report_real_coloc import rows, write_tsv

LOCUS = 'chr3_112685041_113685041'
GENE = 'ENSG00000243795.1'
MARKERS = ('rs13086367', 'rs2613946', 'rs2399434')
BOOTSTRAP_SEEDS = {'EUR': 20261229, 'EAS': 20261230}
REPLICATES = 10_000
EXCLUDED = 'rs2613961'
ANCHOR, SIGMOID_LEAD, TRANSVERSE_LEAD = MARKERS
SIGMOID_SECOND = 'rs2293560'
ALLELES = {**dict.fromkeys(MARKERS, ('A', 'G')), EXCLUDED: ('G', 'C'), SIGMOID_SECOND: ('C', 'T')}
VCF = BASE + 'ALL.chr3.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
CACHE = RAW / 'phase3_linc02044'


def match_positions(gwas, precision, markers=MARKERS):
    """Tie submitted GRCh37 identifiers to GRCh38 keys and effect alleles in both fits."""
    records = [r for r in gwas if r['rsid'] in markers]
    positions = {}
    for rsid in markers:
        ref, alt = ALLELES[rsid]
        raw = unique((r for r in records if r['rsid'] == rsid), rsid)
        location, alleles = raw['Variant_id'].split('_')
        chrom, pos = location.split(':')
        if (chrom != '3' or raw['chromosome'] != '3' or raw['hm_code'] != '10'
                or alleles != f'{ref}/{alt}' or (raw['other_allele'], raw['effect_allele']) != (ref, alt)):
            raise ValueError(f'Unexpected GWAS orientation at {rsid}')
        for tissue in ('Colon_Sigmoid', 'Colon_Transverse'):
            fit = unique((r for r in precision if r['rsid'] == rsid and r['tissue'] == tissue), rsid)
            if (fit['locus'], fit['gene_id'], fit['key'], fit['effect_allele']) != (
                    LOCUS, GENE, variant(raw, 'gwas'), alt):
                raise ValueError(f'Tissue alignment mismatch at {rsid}')
        positions[rsid] = int(pos)
    if len(set(positions.values())) != len(markers):
        raise ValueError('Expected distinct GRCh37 positions')
    return positions


def sigmoid_position(gwas, signals):
    """Check the excluded G/C record separately, without inferring GWAS strand."""
    signal = unique((r for r in signals if r['tissue'] == 'Colon_Sigmoid'
                     and r['gtex_rank'] == '1'), EXCLUDED)
    raw = unique((r for r in gwas if r['rsid'] == EXCLUDED), EXCLUDED)
    if (signal['rsid'], signal['input_status'], signal['shared_eqtl_lead']) != (
            EXCLUDED, 'palindromic_snp', SIGMOID_LEAD):
        raise ValueError('Unexpected sigmoid signal or retained lead')
    if (raw['chromosome'] != '3' or raw['hm_code'] != '5' or raw['Variant_id'] != '3:112829161_G/C'
            or (raw['other_allele'], raw['effect_allele']) != ('G', 'C')
            or signal['variant_id'] != f"chr3_{raw['base_pair_location']}_G_C_b38"):
        raise ValueError(f'Unexpected coordinates or alleles at {EXCLUDED}')
    return int(raw['Variant_id'].split('_')[0].split(':')[1])


def dosages(bits):
    return [a + b for a, b in zip(bits[::2], bits[1::2], strict=True)]


def correlations(x, y):
    """Adjacent 0/1 entries are phased VCF ALT indicators for one person."""
    if len(x) != len(y) or len(x) % 2 or set(x) != {0, 1} or set(y) != {0, 1}:
        raise ValueError('Expected paired, polymorphic haplotypes')
    counts = Counter(zip(x, y))
    hap_r = correlation(x, y)
    dosage_r = correlation(dosages(x), dosages(y))
    return counts, hap_r, dosage_r


def pair_stats(x, y):
    counts, hap_r, dosage_r = correlations(x, y)
    return dict(n_AA=counts[0, 0], n_AG=counts[0, 1], n_GA=counts[1, 0], n_GG=counts[1, 1],
                haplotype_r=f'{hap_r:.9f}', haplotype_r2=f'{hap_r**2:.9f}',
                dosage_r=f'{dosage_r:.9f}', dosage_r2=f'{dosage_r**2:.9f}')


def sigmoid_stats(x, y):
    """Report only squared correlations for rs2613961 G/C and rs2613946 A/G."""
    counts, hap_r, dosage_r = correlations(x, y)
    return dict(n_GA=counts[0, 0], n_GG=counts[0, 1], n_CA=counts[1, 0], n_CG=counts[1, 1],
                haplotype_r2=f'{hap_r**2:.9f}', dosage_r2=f'{dosage_r**2:.9f}')


def dosage_statistics(people):
    """Keep the two comparisons to the shared marker paired in every draw."""
    anchor, sigmoid, transverse = zip(*people, strict=True)
    rs = correlation(anchor, sigmoid)
    rt = correlation(anchor, transverse)
    return rs, rt, correlation(sigmoid, transverse), rs**2 - rt**2


def bootstrap_ld(pop, hap, labels, replicates=REPLICATES):
    """Resample people within their source population, holding its size fixed."""
    people = list(zip(*(dosages(hap[m]) for m in MARKERS), strict=True))
    strata = defaultdict(list)
    for label, person in zip(labels, people, strict=True):
        strata[label].append(person)
    groups = [strata[k] for k in sorted(strata)]
    rng = Random(BOOTSTRAP_SEEDS[pop])
    observed = dosage_statistics(people)
    draws = []
    for _ in range(replicates):
        sample = [person for group in groups for person in rng.choices(group, k=len(group))]
        # correlation raises on zero variance. Do not drop or replace such draws.
        draws.append(dosage_statistics(sample))

    pairs = [('dosage_r', x, y, '') for x, y in combinations(MARKERS, 2)]
    stats = pairs + [('delta_r2', *MARKERS)]
    result = []
    for (name, a, b, c), value, series in zip(stats, observed, zip(*draws), strict=True):
        cut = quantiles(series, n=40, method='inclusive')
        result.append(dict(panel=pop, n_people=len(people), replicates=replicates,
                           statistic=name, rsid1=a, rsid2=b, rsid3=c,
                           estimate=f'{value:.9f}', p025=f'{cut[0]:.9f}', p975=f'{cut[-1]:.9f}'))
    return result


def reference_haplotypes(offline, markers=MARKERS):
    region = unique((r for r in rows(DATA / 'acquisition/regions.tsv') if r['locus'] == LOCUS), LOCUS)
    precision = list(rows(OUT / 'linc02044_precision.tsv'))
    gwas = [r for r in source_rows(GWAS, region, offline) if r['rsid'] in (*markers, EXCLUDED)]
    positions = match_positions(gwas, precision, markers)
    positions[EXCLUDED] = sigmoid_position(gwas, rows(OUT / 'linc02044_signals.tsv'))
    if positions[SIGMOID_LEAD] != 112825573 or len(set(positions.values())) != len(positions):
        raise ValueError('Unexpected sigmoid marker positions')
    header = verified_range(CACHE / 'header.bgz', VCF, 0, 9163,
                            '8d9df51d2cc3cf802de54a18186d1199bba657f8fb53f7ca2e5d0e1a5e163439', offline)
    block = verified_range(CACHE / 'chr3.bgz', VCF, 604490808, 605905540,
                           'fb3554aade2d3fa7047438638dad89538923bc9944d2cbb30151f7e4c7cc1e73', offline)
    indices = populations(offline, vcf_header=header)
    records = reference_rows(block, set(positions.values()), chromosome=b'3')
    haplotypes = {pop: {} for pop in indices}
    for rsid, pos in positions.items():
        row = unique(records[pos], rsid)
        ref, alt = ALLELES[rsid]
        if row[3:5] != [ref, alt]:
            raise ValueError(f'Unexpected VCF REF/ALT at {rsid}')
        # Use the reference panel ALT for counting, even when study strand is uncertain.
        target = dict(pos=pos, effect_allele=alt, other_allele=ref)
        counts = dict(effect_counts(target, row, indices))
        for pop, members in indices.items():
            bits = [int(row[9 + i][j]) for i in members for j in (0, 2)]
            if sum(bits) != counts[pop]:
                raise ValueError(f'ALT count mismatch for {rsid} in {pop}')
            haplotypes[pop][rsid] = bits

    ids = {r['rsid']: f"chr3_{r['base_pair_location']}_{r['other_allele']}_{r['effect_allele']}_b38"
           for r in gwas}
    return positions, indices, haplotypes, ids


def audit(offline):
    positions, indices, haplotypes, _ = reference_haplotypes(offline)

    def compare(a, b, stats, pop):
        hap = haplotypes[pop]
        return dict(panel=pop, n_people=len(indices[pop]), rsid1=a, rsid2=b,
                    pos1_grch37=positions[a], pos2_grch37=positions[b],
                    **stats(hap[a], hap[b]))

    shared = [compare(a, b, pair_stats, pop) for pop in indices for a, b in combinations(MARKERS, 2)]
    sigmoid = [compare(EXCLUDED, SIGMOID_LEAD, sigmoid_stats, pop) for pop in indices]
    panel = sample_panel(offline)
    bootstrap = []
    for pop, members in indices.items():
        labels = [panel[i][1] for i in members]
        if len(set(labels)) != 5 or not all(labels):
            raise ValueError(f'Unexpected source populations in {pop}')
        bootstrap.extend(bootstrap_ld(pop, haplotypes[pop], labels))
    return shared, sigmoid, bootstrap


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    shared, sigmoid, bootstrap = audit(offline=parser.parse_args().source == 'cached')
    write_tsv(OUT / 'linc02044_ld.tsv', shared)
    write_tsv(OUT / 'linc02044_sigmoid_ld.tsv', sigmoid)
    write_tsv(OUT / 'linc02044_ld_bootstrap.tsv', bootstrap)
    print(f'Checked shared and excluded marker pairs with {REPLICATES} draws per panel for shared markers.')
