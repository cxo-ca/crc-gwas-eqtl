"""Trace missing GWAS peaks and rank the best shared GWAS SNP in each candidate group."""
import argparse
from collections import defaultdict
from functools import cache
from pathlib import Path

from acquire_regional_sumstats import RAW, SOURCES
from audit_previous_stages import variant
from lib_remote_tabix import RemoteTabix
from report_real_coloc import group, rows, write_tsv

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/followup'
DATA = ROOT / 'data/processed'
ABSENT = 'position_absent_from_imported_source'
GWAS_FIELDS = dict(rsid='peak_rsid', p_value='p', standard_error='se', effect_allele_frequency='eaf',
                   effect_allele='effect_allele', other_allele='other_allele', beta='beta',
                   hm_code='hm_code', hm_coordinate_conversion='hm_coordinate_conversion')


def unique(records, label):
    matches = list(records)
    if len(matches) != 1:
        raise ValueError(f'{label}: expected one record, found {len(matches)}')
    return matches[0]


def rank_shared(gwas, shared):
    """Rank by GWAS p in the cleaned locus, counting strictly smaller p-values."""
    if not shared or not shared.keys() <= gwas.keys():
        raise ValueError('Missing or unknown shared variant')
    if any(gwas[k]['p'] != p for k, p in shared.items()):
        raise ValueError('Shared GWAS p-value mismatch')
    best = min(map(float, shared.values()))
    key = unique((k for k, p in shared.items() if float(p) == best), 'best shared SNP')
    rank = 1 + sum(float(r['p']) < best for r in gwas.values())
    return gwas[key], rank


def audit():
    selected = list(rows(OUT / 'group_review.tsv'))
    groups = {group(r) for r in selected}
    if not groups or len(groups) != len(selected):
        raise ValueError('Empty or duplicate candidate groups')
    loci = {k[0] for k in groups}
    missing = defaultdict(list)
    for r in rows(ROOT / 'results/final/missing_peak_audit.tsv'):
        if r['missing_trait'] == 'eqtl':
            missing[group(r)].append(r)
    gwas = {locus: {} for locus in loci}
    for r in rows(DATA / 'harmonization/gwas.cleaned.tsv.gz'):
        if r['locus'] in loci:
            locus = gwas[r['locus']]
            if r['key'] in locus or r['build'] != 'GRCh38' or not 0 < float(r['p']) <= 1:
                raise ValueError(f"Invalid cleaned GWAS record: {r['key']}")
            locus[r['key']] = r
    shared = {k: {} for k in groups}
    for r in rows(DATA / 'harmonization/shared.aligned.tsv.gz'):
        k = group(r)
        if k in groups:
            if r['key'] in shared[k] or r['build'] != 'GRCh38':
                raise ValueError(f"Invalid shared record: {k} {r['key']}")
            shared[k][r['key']] = r['p_gwas']

    peaks = {}
    for locus, records in gwas.items():
        best = min(float(r['p']) for r in records.values())
        peaks[locus] = unique((r for r in records.values() if float(r['p']) == best), locus)
    indices = {int(p['source_row']) for p in peaks.values()}
    regional = {i: r for i, r in enumerate(rows(DATA / 'acquisition/gwas.regional.tsv.gz'), 1)
                if i in indices}
    tss = {(r['gene_id'], r['tissue']): int(r['tss'])
           for r in rows(DATA / 'acquisition/gtex_expression_sdY.tsv')}
    for r in selected:
        k = group(r)
        peak = peaks[k[0]]
        a = unique(missing[k], k)
        original = regional[int(peak['source_row'])]
        key = ':'.join([peak['chr'], peak['pos'], *sorted([peak['effect_allele'], peak['other_allele']])])
        if not (original.items() <= peak.items() and key == peak['key'] == a['key'] == r['strongest_clean_gwas_key']
                and int(peak['pos']) - tss[k[1:]] == int(a['tss_distance'])
                and peak['p'] == r['strongest_clean_gwas_p'] and a['source_rsid'] == peak['source_rsid']
                and all(a['source_' + f] == peak[f] for f in ('beta', 'se', 'p'))
                and a['reason'] == r['gwas_peak_absence_reason'] == ABSENT and a['source_rows_at_position'] == '0'
                and r['strongest_clean_gwas_in_shared'] == 'False' and key not in shared[k]
                and len(shared[k]) == int(r['n_shared']) and r['representative_key'] in shared[k]):
            raise ValueError(f'Inconsistent peak evidence: {k}')
        best, rank = rank_shared(gwas[k[0]], shared[k])
        yield dict(locus=k[0], gene_id=k[1], gene_symbol=r['gene_symbol'], tissue=k[2],
                   build=peak['build'], peak_key=key, peak_rsid=peak['source_rsid'],
                   effect_allele=peak['effect_allele'], other_allele=peak['other_allele'],
                   beta=peak['beta'], se=peak['se'], p=peak['p'], eaf=a['source_effect_allele_frequency'],
                   hm_code=peak['hm_code'], hm_coordinate_conversion=peak['hm_coordinate_conversion'],
                   regional_row=peak['source_row'], tss_distance=a['tss_distance'],
                   eqtl_rows_at_peak=a['source_rows_at_position'], n_clean_gwas=len(gwas[k[0]]),
                   n_shared=len(shared[k]), best_shared_key=best['key'], best_shared_rsid=best['source_rsid'],
                   best_shared_p=best['p'], best_shared_rank=rank, h4_representative_rsids=r['representative_rsids'])


def verify_record(r, fetch):
    key, tissue = r['peak_key'], r['tissue']
    raw = unique((a for a in fetch('GCST90129505', key) if variant(a, 'gwas') == key), key)
    if any(raw[src] != r[dst] for src, dst in GWAS_FIELDS.items()):
        raise ValueError(f'GWAS source mismatch: {key}')
    if fetch(tissue, key):
        raise ValueError(f'Unexpected eQTL records: {tissue} {key}')
    control = r['best_shared_key']
    if not any(variant(a, 'eqtl') == control and a['gene_id'].split('.')[0] == r['gene_id'].split('.')[0]
               for a in fetch(tissue, control)):
        raise ValueError(f"Missing eQTL positive control: {tissue} {r['gene_id']} {control}")


def verify_sources(results, offline):
    sources = {name: RemoteTabix(url, RAW / 'peak_validation' / name, offline=offline)
               for name, url in SOURCES.items()}

    @cache
    def fetch(name, key):
        chrom, pos, *_ = key.split(':')
        src = sources[name]
        header = src.get_header().lstrip('#').split('\t')
        return [dict(zip(header, line.split('\t'), strict=True))
                for line in src.fetch(chrom, int(pos), int(pos))]

    for r in results:
        verify_record(r, fetch)
    for name, source in sources.items():
        print(name, 'index SHA-256', source.manifest['index']['sha256'])
    print('GWAS columns:', sources['GCST90129505'].get_header())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', choices=['online', 'cached'], help='Also check indexed GWAS and GTEx records')
    args = parser.parse_args()
    results = list(audit())
    if args.source:
        verify_sources(results, offline=args.source == 'cached')
    write_tsv(OUT / 'candidate_peak_qc.tsv', results)
    print(len(results), 'groups,', len({r['locus'] for r in results}), 'loci')
