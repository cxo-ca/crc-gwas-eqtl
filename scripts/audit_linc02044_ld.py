"""Compare LINC02044 markers and check tagging of the excluded sigmoid signal."""
import argparse
from collections import Counter
from itertools import combinations
from statistics import correlation

from acquire_regional_sumstats import RAW
from audit_candidate_peaks import DATA, OUT, unique
from audit_lmod1_coverage import GWAS, source_rows
from audit_lmod1_reference import BASE, effect_counts, populations, reference_rows, verified_range
from audit_previous_stages import variant
from report_real_coloc import rows, write_tsv

LOCUS = 'chr3_112685041_113685041'
GENE = 'ENSG00000243795.1'
MARKERS = ('rs13086367', 'rs2613946', 'rs2399434')
EXCLUDED = 'rs2613961'
SIGMOID_LEAD = 'rs2613946'
VCF = BASE + 'ALL.chr3.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
CACHE = RAW / 'phase3_linc02044'


def match_positions(gwas, precision):
    """Tie submitted GRCh37 identifiers to GRCh38 keys and effect alleles in both fits."""
    records = [r for r in gwas if r['rsid'] in MARKERS]
    positions = {}
    for rsid in MARKERS:
        raw = unique((r for r in records if r['rsid'] == rsid), rsid)
        location, alleles = raw['Variant_id'].split('_')
        chrom, pos = location.split(':')
        if (chrom != '3' or raw['chromosome'] != '3' or raw['hm_code'] != '10'
                or alleles != 'A/G' or (raw['other_allele'], raw['effect_allele']) != ('A', 'G')):
            raise ValueError(f'Unexpected GWAS orientation at {rsid}')
        for tissue in ('Colon_Sigmoid', 'Colon_Transverse'):
            fit = unique((r for r in precision if r['rsid'] == rsid and r['tissue'] == tissue), rsid)
            if (fit['locus'], fit['gene_id'], fit['key'], fit['effect_allele']) != (
                    LOCUS, GENE, variant(raw, 'gwas'), 'G'):
                raise ValueError(f'Tissue alignment mismatch at {rsid}')
        positions[rsid] = int(pos)
    if len(set(positions.values())) != len(MARKERS):
        raise ValueError('Expected three distinct GRCh37 positions')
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


def correlations(x, y):
    """Adjacent 0/1 entries are phased VCF ALT indicators for one person."""
    if len(x) != len(y) or len(x) % 2 or set(x) != {0, 1} or set(y) != {0, 1}:
        raise ValueError('Expected paired, polymorphic haplotypes')
    counts = Counter(zip(x, y))
    hap_r = correlation(x, y)
    dosage_x = [a + b for a, b in zip(x[::2], x[1::2])]
    dosage_y = [a + b for a, b in zip(y[::2], y[1::2])]
    dosage_r = correlation(dosage_x, dosage_y)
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


def audit(offline):
    region = unique((r for r in rows(DATA / 'acquisition/regions.tsv') if r['locus'] == LOCUS), LOCUS)
    precision = list(rows(OUT / 'linc02044_precision.tsv'))
    gwas = [r for r in source_rows(GWAS, region, offline) if r['rsid'] in (*MARKERS, EXCLUDED)]
    positions = match_positions(gwas, precision)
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
        ref, alt = ('G', 'C') if rsid == EXCLUDED else ('A', 'G')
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

    def compare(a, b, stats, pop):
        hap = haplotypes[pop]
        return dict(panel=pop, n_people=len(indices[pop]), rsid1=a, rsid2=b,
                    pos1_grch37=positions[a], pos2_grch37=positions[b],
                    **stats(hap[a], hap[b]))

    shared = [compare(a, b, pair_stats, pop) for pop in indices for a, b in combinations(MARKERS, 2)]
    sigmoid = [compare(EXCLUDED, SIGMOID_LEAD, sigmoid_stats, pop) for pop in indices]
    return shared, sigmoid


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    shared, sigmoid = audit(offline=parser.parse_args().source == 'cached')
    write_tsv(OUT / 'linc02044_ld.tsv', shared)
    write_tsv(OUT / 'linc02044_sigmoid_ld.tsv', sigmoid)
    print('Verified three shared pairs and the excluded sigmoid marker pair in each reference panel.')
