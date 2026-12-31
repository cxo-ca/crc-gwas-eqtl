"""Compare LINC02044 minor frequencies without assigning a minor base to GTEx."""
import argparse
import hashlib

from audit_candidate_peaks import DATA, OUT, ROOT, unique
from audit_linc02044_ld import (ALLELES, GENE, MARKERS, SIGMOID_SECOND, TRANSVERSE_LEAD,
                                reference_haplotypes)
from audit_linc02044_secondary import check_signals
from audit_linc02044_signals import ARCHIVE, TISSUES, read_source, signals, study_rows
from audit_lmod1_reference import max_r2
from report_real_coloc import rows, write_tsv


def tissue_sizes():
    path = DATA / 'acquisition/gtex_expression_sdY.tsv'
    manifest = ROOT / 'results/coloc/20260923_094957_real/input_sha256.tsv'
    expected = unique((r for r in rows(manifest) if ROOT / r['path'] == path), path)['sha256']
    if hashlib.sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest() != expected:
        raise ValueError('Changed GTEx sample metadata')
    meta = [r for r in rows(path) if r['gene_id'] == GENE]
    return {t: int(unique((r for r in meta if r['tissue'] == t), t)['n']) for t in TISSUES}


def tissue_rows(records, ids, sizes):
    selected = {}
    for index, r in records:
        k = r['source_rsid']
        if k not in ids:
            continue
        t = r['tissue']
        ref, alt = ALLELES[k]
        if ((t, k) in selected or r['build'] != 'GRCh38' or r['chr'] != '3'
                or (r['other_allele'], r['effect_allele']) != (ref, alt)
                or r['source_variant'] + '_b38' != ids[k]
                or f"chr3_{r['pos']}_{ref}_{alt}_b38" != ids[k]):
            raise ValueError(f'Duplicate or mismatched GTEx variant: {t} {k}')
        if (t not in sizes or sizes[t] <= 0 or int(r['an']) != 2 * sizes[t]
                or not 0 < float(r['maf']) <= 0.5):
            raise ValueError(f'Unexpected allele number or minor frequency: {t} {k}')
        selected[t, k] = dict(tissue=t, rsid=k, variant_id=ids[k], eqtl_row=index,
                              gtex_an=int(r['an']), gtex_maf=r['maf'])
    if set(selected) != {(t, k) for t in sizes for k in ids}:
        raise ValueError('Incomplete tissue-by-marker comparison')
    return selected


def panel_frequency(bits, alleles):
    n, alt = len(bits), sum(bits)
    if not 0 < alt < n:
        raise ValueError('Expected a polymorphic reference marker')
    if 2 * alt == n:
        return 'NA', 0.5
    minor = alleles[1] if 2 * alt < n else alleles[0]
    return minor, min(alt, n - alt) / n


def haplotype_bound(selected, tissue):
    a, b = SIGMOID_SECOND, TRANSVERSE_LEAD
    p, q = (float(selected[tissue, k]['gtex_maf']) for k in (a, b))
    # Work on a unit mass. No rounded genotype counts or allele orientation needed.
    return dict(tissue=tissue, rsid1=a, rsid2=b, maf1=p, maf2=q,
                max_haplotype_r2=f'{max_r2(p, q, 1.0):.9f}')


def summarize(selected, panels):
    frequencies = []
    for t in TISSUES:
        for k in ALLELES:
            row = selected[t, k].copy()
            for pop, hap in panels.items():
                minor, maf = panel_frequency(hap[k], ALLELES[k])
                row[pop + '_an'] = len(hap[k])
                row[pop + '_minor'] = minor
                row[pop + '_maf'] = f'{maf:.9f}'
                row[pop + '_gap_pp'] = f"{100 * abs(maf - float(row['gtex_maf'])):.6f}"
            frequencies.append(row)

    return frequencies, [haplotype_bound(selected, t) for t in TISSUES]


def audit(offline):
    _, _, panels, ids = reference_haplotypes(offline, (*MARKERS, SIGMOID_SECOND))
    selected = tissue_rows(study_rows('acquisition/eqtl.regional'), ids, tissue_sizes())
    official = list(signals(read_source(ARCHIVE + '.tar', offline)))
    check_signals(official, ids)
    by_id = {vid: k for k, vid in ids.items()}
    for tissue, index, hit in official:
        row = selected[tissue, by_id[hit['variant_id']]]
        if float(row['gtex_maf']) != float(hit['maf']):
            raise ValueError(f'GTEx stepwise frequency mismatch: {tissue} row {index}')
    return summarize(selected, panels)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    frequencies, bounds = audit(offline=parser.parse_args().source == 'cached')
    write_tsv(OUT / 'linc02044_frequencies.tsv', frequencies)
    write_tsv(OUT / 'linc02044_r2_bounds.tsv', bounds)
