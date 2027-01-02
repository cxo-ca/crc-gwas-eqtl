"""Trace GTEx v8 stepwise LINC02044 signals through the original coloc inputs."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import subprocess
import tarfile
from shutil import which

from acquire_regional_sumstats import RAW
from audit_candidate_peaks import DATA, OUT, ROOT, unique
from audit_linc02044_ld import GENE, LOCUS
from report_real_coloc import labf, logsum, rows, sha, write_tsv

TISSUES = ('Colon_Sigmoid', 'Colon_Transverse')
ARCHIVE = 'GTEx_Analysis_v8_eQTL_independent'
SOURCES = {
    ARCHIVE + '.tar': ('https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/'
                       + ARCHIVE + '.tar', '6b2e530f0420eda169cf52753dbd079a7239a92ea9c9dac64d35451ab0bd9a88'),
    'ld.json': (f'https://gtexportal.org/api/v2/dataset/ld?gencodeId={GENE}&datasetId=gtex_v8&itemsPerPage=100000',
                'f65565361a52a08f0a4131ae01d6055135a101fc296baedc1223e48056b76a1a'),
}


def read_source(name, offline):
    path = RAW / 'gtex_independent' / name
    url, expected = SOURCES[name]
    if path.exists() or offline:
        data = path.read_bytes()
    else:
        data = subprocess.check_output([which('curl') or 'curl.exe', '-fsSL', '--retry', '2',
                                        '--max-time', '120', '--max-filesize', '45000000', url])
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f'Unexpected GTEx v8 checksum: {name}')
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(data)
    return data


def signals(data):
    with tarfile.open(fileobj=io.BytesIO(data), mode='r:') as archive:
        for tissue in TISSUES:
            name = f'{ARCHIVE}/{tissue}.v8.independent_eqtls.txt.gz'
            with archive.extractfile(name) as raw, gzip.open(raw, 'rt', encoding='utf-8') as f:
                hits = [(i, r) for i, r in enumerate(csv.DictReader(f, delimiter='\t'), 1)
                        if r['gene_id'] == GENE]
            if [r['rank'] for _, r in hits] != ['1', '2'] or len({r['variant_id'] for _, r in hits}) != 2:
                raise ValueError(f'Unexpected stepwise signals in {tissue}')
            for i, r in hits:
                yield tissue, i, r


def ld_pairs(payload):
    page = payload['paging_info']
    if (page['numberOfPages'], page['page'], page['totalNumberOfItems']) != (1, 0, len(payload['data'])):
        raise ValueError('Incomplete GTEx LD response')
    pairs = {}
    for labels, r2 in payload['data']:
        a, b = sorted(labels.split(','))
        if a == b or (a, b) in pairs or not 0 <= r2 <= 1:
            raise ValueError(f'Invalid or duplicate pair: {labels}')
        pairs[a, b] = r2
    return pairs


def study_rows(relative):
    path = DATA / (relative + '.tsv.gz')
    manifest = ROOT / 'results/coloc/20260923_094957_real/input_sha256.tsv'
    if sha(path) != unique((r for r in rows(manifest) if ROOT / r['path'] == path), path)['sha256']:
        raise ValueError(f'Changed baseline: {path}')
    for i, r in enumerate(rows(path), 1):
        if r['locus'] == LOCUS and r.get('gene_id', '') in ('', GENE):
            yield i, r


def signal_coverage(tissue, data, hits, ld):
    """Partition the full marginal input, keeping each sentinel out of pair counts."""
    first, second = sorted(hits, key=lambda h: int(h['gtex_rank']))
    a, b = first['variant_id'], second['variant_id']
    groups = {k: [] for k in ('rank1_self', 'rank2_self', 'both', 'rank1_only', 'rank2_only', 'neither')}
    evidence = {'eqtl_abf_share': [], 'gwas_abf_share': [], 'share_given_h4': []}
    for i, (vid, r) in enumerate(data.items()):
        if vid in (a, b):
            group = 'rank1_self' if vid == a else 'rank2_self'
        else:
            one = tuple(sorted((a, vid))) in ld
            two = tuple(sorted((b, vid))) in ld
            if one and two:
                group = 'both'
            elif one or two:
                group = 'rank1_only' if one else 'rank2_only'
            else:
                group = 'neither'
        groups[group].append(i)
        gw = labf(float(r['beta_gwas']), float(r['se_gwas']), 0.2)
        eq = labf(float(r['beta_eqtl_aligned']), float(r['se_eqtl']), 0.15 * float(r['sdY']))
        evidence['eqtl_abf_share'].append(eq)
        evidence['gwas_abf_share'].append(gw)
        evidence['share_given_h4'].append(gw + eq)

    totals = {k: logsum(values) for k, values in evidence.items()}
    for group, members in groups.items():
        row = dict(tissue=tissue, rank1_rsid=first['rsid'], rank2_rsid=second['rsid'],
                   between_r2=ld.get(tuple(sorted((a, b))), 'NA'), group=group, n=len(members))
        for k, values in evidence.items():
            share = math.fsum(math.exp(values[i] - totals[k]) for i in members)
            row[k] = f'{share:.12g}'
        yield row


def audit(official, ld):
    gwas = list(study_rows('acquisition/gwas.regional'))
    eqtl = list(study_rows('acquisition/eqtl.regional'))
    removed = {(r['dataset'], int(r['source_row'])): r['reasons']
               for _, r in study_rows('harmonization/excluded_rows')}
    aligned = {t: {} for t in TISSUES}
    for _, r in study_rows('harmonization/shared.aligned'):
        data = aligned[r['tissue']]
        vid = r['eqtl_source_variant'] + '_b38'
        if vid in data:
            raise ValueError(f'Duplicate aligned variant: {vid}')
        data[vid] = r
    first, second = aligned.values()
    if len(first) != 3248 or list(first) != list(second):
        raise ValueError('Expected 3248 identical ordered variants in both tissues')
    ids = {v for pair in ld for v in pair}
    overlap = sum(a in first and b in first for a, b in ld)
    coverage = dict(ld_variants=len(ids), ld_pairs=len(ld), input_variants=len(first),
                    input_pairs=math.comb(len(first), 2), matched_variants=len(ids.intersection(first)),
                    matched_pairs=overlap)

    result = []
    for tissue, index, hit in official:
        vid = hit['variant_id']
        ei, e = unique(((i, r) for i, r in eqtl if r['tissue'] == tissue
                        and r['source_variant'] + '_b38' == vid), vid)
        gi, g = unique(((i, r) for i, r in gwas if r['pos'] == e['pos'] and
                        (r['other_allele'], r['effect_allele']) == (e['other_allele'], e['effect_allele'])), vid)
        if (g['source_rsid'] != e['source_rsid'] or g['build'] != 'GRCh38' or e['build'] != 'GRCh38'
                or vid != f"chr3_{g['pos']}_{g['other_allele']}_{g['effect_allele']}_b38"):
            raise ValueError(f'Inconsistent alleles or ID: {vid}')
        data = aligned[tissue]
        lead = min(data, key=lambda k: float(data[k]['p_eqtl']))
        fit = unique((r for r in rows(OUT / 'tissue_signals.tsv') if r['gene_id'] == GENE
                      and r['tissue'] == tissue and float(r['p12']) == 1e-5), tissue)
        if data[lead]['eqtl_rsids'] != fit['min_eqtl_p_rsid']:
            raise ValueError('Marginal lead mismatch')
        reasons = (removed.get(('gwas', gi)), removed.get(('eqtl', ei)))
        if vid in data:
            a = data[vid]
            if reasons != (None, None) or (int(a['gwas_source_row']), int(a['eqtl_source_row'])) != (gi, ei):
                raise ValueError(f'Unexpected input provenance: {vid}')
            rank = 1 + sum(float(r['p_eqtl']) < float(a['p_eqtl']) for r in data.values())
            status = 'shared'
        elif reasons == ('palindromic_snp', 'palindromic_snp'):
            rank, status = 'NA', 'palindromic_snp'
        else:
            raise ValueError(f'Unexplained omission: {vid}')
        result.append(dict(tissue=tissue, gtex_row=index, gtex_rank=hit['rank'], variant_id=vid,
                           rsid=e['source_rsid'], gtex_num_var=hit['num_var'], gtex_slope=hit['slope'],
                           gtex_slope_se=hit['slope_se'], gtex_pval_nominal=hit['pval_nominal'],
                           gwas_row=gi, eqtl_row=ei, input_status=status, shared_eqtl_rank=rank,
                           h4_rsid=fit['h4_rsid'], shared_eqtl_lead=fit['min_eqtl_p_rsid'],
                           gtex_r2_to_lead=ld.get(tuple(sorted((lead, vid))), 'NA')))
    by_signal = []
    for tissue, data in aligned.items():
        hits = [r for r in result if r['tissue'] == tissue]
        by_signal.extend(signal_coverage(tissue, data, hits, ld))
    return result, coverage, by_signal


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    offline = parser.parse_args().source == 'cached'
    table = signals(read_source(ARCHIVE + '.tar', offline))
    pairs = ld_pairs(json.loads(read_source('ld.json', offline)))
    result, coverage, by_signal = audit(table, pairs)
    write_tsv(OUT / 'linc02044_signals.tsv', result)
    write_tsv(OUT / 'linc02044_gtex_ld_coverage.tsv', by_signal)
    print(json.dumps(coverage))
