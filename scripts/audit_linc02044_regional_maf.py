"""Contrast reported GTEx minor frequencies with Phase 3 across the fixed LINC02044 input."""
import argparse
import math
from collections import Counter, defaultdict
from fractions import Fraction
from statistics import median

from audit_candidate_peaks import OUT
from audit_linc02044_coverage import evidence_weights, reference_sites, targets
from audit_linc02044_frequencies import tissue_sizes
from audit_linc02044_signals import TISSUES, study_rows
from report_real_coloc import write_tsv


def tissue_frequency(fit, source, tissue, expected_an):
    """Check the original GRCh38 row before comparing unpolarized frequencies."""
    variant = f"chr3_{fit['pos']}_{fit['other_allele']}_{fit['effect_allele']}"
    if (source['build'] != 'GRCh38' or source['chr'] != '3' or fit['tissue'] != tissue
            or source['source_variant'] != variant or fit['eqtl_source_variant'] != variant
            or source['source_rsid'] != fit['eqtl_rsids'] or fit['gwas_rsids'] != fit['eqtl_rsids']
            or any(source[k] != fit[k] for k in ('build', 'chr', 'pos', 'tissue', 'other_allele',
                                                'effect_allele'))):
        raise ValueError(f'GTEx row mismatch at {variant}')
    an, maf = int(source['an']), Fraction(source['maf'])
    if not 0 < an <= expected_an or an % 2 or not 0 < maf <= Fraction(1, 2):
        raise ValueError(f'Invalid GTEx allele number or MAF at {variant}')
    return an, maf


def compare_tissue(selected, sites, source, tissue, expected_an, weights):
    """Groups overlap. Every weight retains its denominator over all original variants."""
    column = TISSUES.index(tissue)
    prefix = tissue.split('_')[1].lower()
    groups = defaultdict(list)
    counts, gaps, closer = [], {}, {}
    for i, (pair, site) in enumerate(zip(selected.values(), sites, strict=True)):
        fit = pair[column]
        raw = source[int(fit['eqtl_source_row'])]
        an, maf = tissue_frequency(fit, raw, tissue, expected_an)
        counts.append(an)
        groups['all'].append(i)
        groups['full_an' if an == expected_an else 'reduced_an'].append(i)
        if site.maf is None:
            groups['unavailable'].append(i)
            continue
        if site.category == 'both':
            groups['both'].append(i)
        # Compare exact fractions before rounding the reported gaps for display.
        eur, eas = (100 * abs(maf - site.maf[p]) for p in ('EUR', 'EAS'))
        gaps[i] = (eur, eas)
        closer[i] = 'tie' if eur == eas else ('EUR_closer' if eur < eas else 'EAS_closer')
        groups[closer[i]].append(i)

    for group, members in sorted(groups.items()):
        available = [i for i in members if i in gaps]
        tally = Counter(closer[i] for i in available)
        row = dict(tissue=tissue, subset=group, n=len(members),
                   min_an=min(counts[i] for i in members), max_an=max(counts[i] for i in members),
                   n_compared=len(available), n_EUR_closer=tally['EUR_closer'],
                   n_EAS_closer=tally['EAS_closer'], n_tied=tally['tie'])
        for j, pop in enumerate(('EUR', 'EAS')):
            value = median(gaps[i][j] for i in available) if available else None
            row[f'{pop}_median_gap_pp'] = 'NA' if value is None else f'{float(value):.6f}'
        for field, key in [('gwas_abf_share', 'gwas_abf_share'), ('eqtl_abf_share', prefix + '_abf_share'),
                           ('share_given_h4', prefix + '_share_given_h4')]:
            row[field] = f'{math.fsum(weights[key][i] for i in members):.12g}'
        yield row


def audit(offline):
    selected = targets(offline)
    sites = reference_sites(selected, offline)
    source = dict(study_rows('acquisition/eqtl.regional'))
    sizes = tissue_sizes()
    weights = evidence_weights(selected)
    return [row for t in TISSUES
            for row in compare_tissue(selected, sites, source, t, 2 * sizes[t], weights)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    result = audit(offline=parser.parse_args().source == 'cached')
    write_tsv(OUT / 'linc02044_regional_maf.tsv', result)
