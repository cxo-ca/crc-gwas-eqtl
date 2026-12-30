"""Compare the second GTEx sigmoid signal with both colon signals and the retained lead."""
import argparse
import json

from audit_candidate_peaks import OUT
from audit_linc02044_ld import (ALLELES, ANCHOR, EXCLUDED, MARKERS, SIGMOID_LEAD, SIGMOID_SECOND,
                                TRANSVERSE_LEAD, correlations, reference_haplotypes)
from audit_linc02044_signals import ARCHIVE, TISSUES, ld_pairs, read_source, signals
from report_real_coloc import write_tsv


def check_signals(official, ids):
    sigmoid, transverse = TISSUES
    expected = {(sigmoid, '1'): EXCLUDED, (sigmoid, '2'): SIGMOID_SECOND,
                (transverse, '1'): TRANSVERSE_LEAD, (transverse, '2'): ANCHOR}
    for tissue, _, hit in official:
        marker = expected.pop((tissue, hit['rank']), None)
        if marker is None or ids[marker] != hit['variant_id']:
            raise ValueError('Stepwise rank or GRCh38 allele mismatch')
    if expected:
        raise ValueError('Missing GTEx stepwise signal')


def compare(positions, haplotypes, ids, ld):
    result = []
    a = SIGMOID_SECOND
    for panel, hap in haplotypes.items():
        for b in (ANCHOR, EXCLUDED, SIGMOID_LEAD, TRANSVERSE_LEAD):
            counts, hr, dr = correlations(hap[a], hap[b])
            # The excluded G/C site's study strand is uncertain. Keep only squared correlations.
            result.append(dict(panel=panel, n_people=len(hap[a]) // 2,
                               rsid1=a, rsid2=b, pos1_grch37=positions[a], pos2_grch37=positions[b],
                               alt1=ALLELES[a][1], alt2=ALLELES[b][1],
                               n_00=counts[0, 0], n_01=counts[0, 1],
                               n_10=counts[1, 0], n_11=counts[1, 1],
                               haplotype_r='NA' if b == EXCLUDED else f'{hr:.9f}',
                               haplotype_r2=f'{hr**2:.9f}',
                               dosage_r='NA' if b == EXCLUDED else f'{dr:.9f}',
                               dosage_r2=f'{dr**2:.9f}',
                               gtex_gene_r2=ld.get(tuple(sorted((ids[a], ids[b]))), 'NA')))
    return result


def audit(offline):
    positions, _, haplotypes, ids = reference_haplotypes(offline, (*MARKERS, SIGMOID_SECOND))
    check_signals(signals(read_source(ARCHIVE + '.tar', offline)), ids)
    ld = ld_pairs(json.loads(read_source('ld.json', offline)))
    return compare(positions, haplotypes, ids, ld)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    write_tsv(OUT / 'linc02044_secondary_ld.tsv', audit(offline=parser.parse_args().source == 'cached'))
