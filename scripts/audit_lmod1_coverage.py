"""Trace the LMOD1 sigmoid-colon GWAS coverage gap using indexed source records."""
import argparse
import hashlib
from collections import Counter, defaultdict
from decimal import Decimal
from shutil import which

from acquire_regional_sumstats import RAW, SOURCES
from audit_candidate_peaks import DATA, OUT, unique
from audit_previous_stages import variant
from harmonize_regional_sumstats import key
from lib_remote_tabix import RemoteTabix
from report_real_coloc import group, rows, write_tsv

TARGET = ('chr1_201416318_202416318', 'ENSG00000163431.12', 'Colon_Sigmoid')
GWAS = 'GCST90129505'


def source_rows(name, region, offline):
    src = RemoteTabix(SOURCES[name], RAW / 'peak_validation' / name, offline=offline,
                      curl=which('curl') or 'curl.exe')
    header = src.get_header().lstrip('#').split('\t')
    digest = hashlib.sha256()
    count = 0
    for line in src.fetch(region['chr'], int(region['start']), int(region['end'])):
        digest.update((line + '\n').encode())
        count += 1
        yield dict(zip(header, line.split('\t'), strict=True))
    print(name, count, 'rows, SHA-256', digest.hexdigest(), 'index', src.manifest['index']['sha256'])


def stage_counts(path):
    result = Counter()
    for r in rows(DATA / path):
        if group(r) == TARGET:
            k = key(r)
            if r['build'] != 'GRCh38' or r.get('key', k) != k:
                raise ValueError(f'Invalid build or key in {path}')
            result[k] += 1
    return result


def classify(at_position, alleles, gene, regional, cleaned, shared):
    """Counts refer to one cleaned GWAS variant, including its exact allele pair."""
    if not (at_position >= alleles >= gene == regional >= cleaned == shared >= 0):
        raise ValueError('Inconsistent source, regional, cleaned or shared counts')
    if not at_position:
        return 'position_absent'
    if not alleles:
        return 'other_alleles'
    if not gene:
        return 'other_gene'
    return 'shared' if shared else 'not_in_clean_eqtl'


def audit(offline):
    locus, gene_id, tissue = TARGET
    region = unique((r for r in rows(DATA / 'acquisition/regions.tsv') if r['locus'] == locus), locus)
    gene = unique((r for r in rows(DATA / 'acquisition/gtex_expression_sdY.tsv')
                   if (r['gene_id'], r['tissue']) == (gene_id, tissue)), gene_id)
    if region['build'] != 'GRCh38' or gene['genome_build'] != 'GRCh38' or gene['chr'] != 'chr' + region['chr']:
        raise ValueError('Inconsistent LMOD1 coordinates')
    prior = unique((r for r in rows(OUT / 'candidate_peak_qc.tsv') if group(r) == TARGET), TARGET)
    gwas = sorted((r for r in rows(DATA / 'harmonization/gwas.cleaned.tsv.gz') if r['locus'] == locus),
                  key=lambda r: Decimal(r['p']))
    if len(gwas) != int(prior['n_clean_gwas']) or len({r['key'] for r in gwas}) != len(gwas):
        raise ValueError('Unexpected cleaned GWAS count or duplicate key')

    original = defaultdict(list)
    for r in source_rows(GWAS, region, offline):
        original[variant(r, 'gwas')].append(r)
    positions, alleles, target = Counter(), Counter(), Counter()
    observed, rsids = defaultdict(set), defaultdict(set)
    for r in source_rows(tissue, region, offline):
        k = variant(r, 'eqtl')
        positions[r['position']] += 1
        alleles[k] += 1
        observed[r['position']].add(k)
        rsids[r['position']].add(r['rsid'])
        if r['gene_id'].split('.')[0] == gene_id.split('.')[0]:
            target[k] += 1

    regional = stage_counts('acquisition/eqtl.regional.tsv.gz')
    cleaned = stage_counts('harmonization/eqtl.cleaned.tsv.gz')
    shared = stage_counts('harmonization/shared.aligned.tsv.gz')
    if not target or target != regional or not cleaned <= regional:
        raise ValueError('LMOD1 eQTL records disagree across stages')
    if set(shared) != {r['key'] for r in gwas} & set(cleaned) or sum(shared.values()) != int(prior['n_shared']):
        raise ValueError('Shared variants disagree with the cleaned intersection or previous audit')
    print('LMOD1 regional, cleaned, shared:', sum(regional.values()), sum(cleaned.values()), sum(shared.values()))

    representative = unique((r for r in rows(OUT / 'group_review.tsv') if group(r) == TARGET), TARGET)
    h4_key = representative['representative_key']
    if h4_key not in shared:
        raise ValueError('H4 representative missing from shared variants')
    cutoff = next(Decimal(r['p']) for r in gwas if r['key'] == h4_key)
    counts, detail = Counter(), []
    previous_p = None
    for i, r in enumerate(gwas, 1):
        k, pos, p = r['key'], r['pos'], Decimal(r['p'])
        if p != previous_p:
            rank, previous_p = i, p
        raw = unique(original[k], k)
        if (key(r) != k or r['build'] != 'GRCh38' or not 0 < p <= 1 or
                any(raw[src] != r[dst] for src, dst in [('rsid', 'source_rsid'), ('p_value', 'p'),
                    ('standard_error', 'se'), ('beta', 'beta'), ('effect_allele', 'effect_allele'),
                    ('other_allele', 'other_allele')])):
            raise ValueError(f'GWAS source mismatch: {k}')
        status = classify(positions[pos], alleles[k], target[k], regional[k], cleaned[k], shared[k])
        counts[status] += 1
        # Report through the H4 representative, plus all other types of mismatch.
        if p <= cutoff or status not in ('shared', 'position_absent'):
            detail.append(dict(rank=rank, key=k, rsid=r['source_rsid'], effect_allele=r['effect_allele'],
                               other_allele=r['other_allele'], p=r['p'], beta=r['beta'], se=r['se'],
                               eaf=raw['effect_allele_frequency'], tss_distance=int(pos) - int(gene['tss']),
                               eqtl_position_rows=positions[pos], eqtl_keys=';'.join(sorted(observed[pos])) or 'NA',
                               eqtl_rsids=';'.join(sorted(rsids[pos])) or 'NA',
                               eqtl_allele_rows=alleles[k], eqtl_gene_rows=target[k], regional_rows=regional[k],
                               cleaned_rows=cleaned[k], shared_rows=shared[k], status=status))
    first = next(r for r in detail if r['shared_rows'])
    if (first['key'], first['rank']) != (prior['best_shared_key'], int(prior['best_shared_rank'])):
        raise ValueError('Best shared variant disagrees with previous audit')
    print('All cleaned GWAS variants:', dict(counts))
    return detail


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    args = parser.parse_args()
    write_tsv(OUT / 'lmod1_coverage.tsv', audit(offline=args.source == 'cached'))
