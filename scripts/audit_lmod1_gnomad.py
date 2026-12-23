"""Cross-check LMOD1 effect alleles against gnomAD v4.1 genomes (GRCh38)."""
import argparse
import gzip
import math

from acquire_regional_sumstats import RAW
from audit_candidate_peaks import DATA, OUT, unique
from audit_lmod1_reference import RANKS, verified_range
from report_real_coloc import rows, write_tsv

URL = ('https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/'
       'gnomad.genomes.v4.1.sites.chr1.vcf.bgz')
RANGES = DATA / 'acquisition/lmod1_gnomad_ranges.tsv'
CACHE = RAW / 'gnomad41_lmod1'
SAMPLES = {'nfe': 34025, 'eas': 2598}


def site_rows(data, pos):
    # The first and last lines may be truncated at the BGZF boundaries.
    records = [line.split('\t') for line in gzip.decompress(data).decode().split('\n')[1:-1]]
    if any(len(row) != 8 or row[0] != 'chr1' for row in records):
        raise ValueError('Expected chr1 sites VCF')
    positions = [int(row[1]) for row in records]
    if not positions or positions != sorted(positions) or not positions[0] < pos < positions[-1]:
        raise ValueError(f'Incomplete interval at {pos}')
    return [row for row in records if int(row[1]) == pos]


def summarize(target, pos, records):
    # All 26 GWAS effect alleles are ALT in this release. Never complement a
    # split multiallelic count or combine records that only share an rsID.
    ref, alt = target['other_allele'], target['effect_allele']
    rsid = target['rsid']
    if target['key'] != f'1:{pos}:' + ':'.join(sorted([ref, alt])):
        raise ValueError(f'GRCh38 key mismatch: {rsid}')
    row = unique((r for r in records if r[3:5] == [ref, alt]), rsid)
    if rsid not in row[2].split(';') or row[6] != 'PASS':
        raise ValueError(f'Unexpected ID or FILTER at {pos}: {row[2]} {row[6]}')
    info = dict(field.partition('=')[::2] for field in row[7].split(';'))
    result = dict(rank=target['rank'], rsid=rsid, pos_grch38=pos, ref=ref, effect_alt=alt,
                  filter=row[6], rows_at_pos=len(records), n_alt_alleles=int(info['n_alt_alleles']),
                  segdup=int('segdup' in info), lcr=int('lcr' in info))
    for group, size in SAMPLES.items():
        ac, an = int(info['AC_' + group]), int(info['AN_' + group])
        if not 0 <= ac <= an <= 2 * size or an == 0:
            raise ValueError(f'Invalid counts at {pos} in {group}')
        # The VCF prints AF to six significant digits.
        if not math.isclose(ac / an, float(info['AF_' + group]), rel_tol=5e-6):
            raise ValueError(f'Frequency mismatch at {pos} in {group}')
        result[group + '_ac'] = ac
        result[group + '_an'] = an
        result[group + '_eaf'] = f'{ac / an:.8f}'
    return result


def audit(offline):
    targets = list(rows(OUT / 'lmod1_coverage.tsv'))
    ranges = list(rows(RANGES))
    if [int(r['rank']) for r in ranges] != RANKS or len({r['pos_grch38'] for r in ranges}) != len(RANKS):
        raise ValueError('Expected a distinct interval for each of 26 target positions')
    result = []
    for r in ranges:
        pos = int(r['pos_grch38'])
        target = unique((t for t in targets if t['rank'] == r['rank']), r['rank'])
        data = verified_range(CACHE / f'{pos}.bgz', URL, int(r['start_byte']),
                              int(r['end_byte']), r['sha256'], offline)
        result.append(summarize(target, pos, site_rows(data, pos)))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    args = parser.parse_args()
    result = audit(offline=args.source == 'cached')
    write_tsv(OUT / 'lmod1_gnomad.tsv', result)
    for group in SAMPLES:
        print(group, sum(r[group + '_ac'] > 0 for r in result[:24]), 'observed among top 24')
