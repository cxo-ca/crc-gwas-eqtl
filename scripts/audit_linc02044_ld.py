"""Compare signed LD for the three LINC02044 markers in two Phase 3 panels."""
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


def pair_stats(x, y):
    """Adjacent 0/1 entries are the two phased G indicators for one person."""
    if len(x) != len(y) or len(x) % 2 or set(x) != {0, 1} or set(y) != {0, 1}:
        raise ValueError('Expected paired, polymorphic haplotypes')
    counts = Counter(zip(x, y))
    hap_r = correlation(x, y)
    dosage_x = [a + b for a, b in zip(x[::2], x[1::2])]
    dosage_y = [a + b for a, b in zip(y[::2], y[1::2])]
    dosage_r = correlation(dosage_x, dosage_y)
    return dict(n_AA=counts[0, 0], n_AG=counts[0, 1], n_GA=counts[1, 0], n_GG=counts[1, 1],
                haplotype_r=f'{hap_r:.9f}', haplotype_r2=f'{hap_r**2:.9f}',
                dosage_r=f'{dosage_r:.9f}', dosage_r2=f'{dosage_r**2:.9f}')


def audit(offline):
    region = unique((r for r in rows(DATA / 'acquisition/regions.tsv') if r['locus'] == LOCUS), LOCUS)
    precision = list(rows(OUT / 'linc02044_precision.tsv'))
    positions = match_positions(source_rows(GWAS, region, offline), precision)
    header = verified_range(CACHE / 'header.bgz', VCF, 0, 9163,
                            '8d9df51d2cc3cf802de54a18186d1199bba657f8fb53f7ca2e5d0e1a5e163439', offline)
    block = verified_range(CACHE / 'chr3.bgz', VCF, 604490808, 605905540,
                           'fb3554aade2d3fa7047438638dad89538923bc9944d2cbb30151f7e4c7cc1e73', offline)
    indices = populations(offline, vcf_header=header)
    records = reference_rows(block, set(positions.values()), chromosome=b'3')
    haplotypes = {pop: {} for pop in indices}
    for rsid, pos in positions.items():
        row = unique(records[pos], rsid)
        if row[3:5] != ['A', 'G']:
            raise ValueError(f'Expected G as ALT at {rsid}')
        target = dict(pos=pos, effect_allele='G', other_allele='A')
        counts = dict(effect_counts(target, row, indices))
        for pop, members in indices.items():
            bits = [int(row[9 + i][j]) for i in members for j in (0, 2)]
            if sum(bits) != counts[pop]:
                raise ValueError(f'G count mismatch for {rsid} in {pop}')
            haplotypes[pop][rsid] = bits
    return [dict(panel=pop, n_people=len(indices[pop]), rsid1=a, rsid2=b,
                 pos1_grch37=positions[a], pos2_grch37=positions[b],
                 **pair_stats(hap[a], hap[b]))
            for pop, hap in haplotypes.items() for a, b in combinations(MARKERS, 2)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    result = audit(offline=parser.parse_args().source == 'cached')
    write_tsv(OUT / 'linc02044_ld.tsv', result)
    print('Verified three G-coded pairs in each reference panel.')
