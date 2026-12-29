"""Audit LMOD1 allele counts and frequency bounds on haplotype r² in 1000G Phase 3."""
import argparse
import gzip
import hashlib
import io
import subprocess
from collections import defaultdict
from shutil import which

from acquire_regional_sumstats import RAW
from audit_candidate_peaks import DATA, OUT, unique
from audit_lmod1_coverage import GWAS, TARGET, source_rows
from audit_previous_stages import variant
from report_real_coloc import rows, write_tsv

BASE = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/'
VCF = 'ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
PANEL = 'integrated_call_samples_v3.20130502.ALL.panel'
# Fixed, inclusive byte ranges for this exact release. The interval spans complete
# BGZF blocks with flanking rows on both sides of the selected positions.
SLICES = {
    'samples.panel': (PANEL, 0, 55155, 'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858'),
    'header.bgz': (VCF, 0, 11328, '2a15b0fef8de45931b0a7f0728f3dd3372379a9763b76c43089357db72725b1a'),
    'chr1.bgz': (VCF, 900867915, 906239570, 'fd46669687f1883deb5500de098cea2ada0bc19b89c996c2613dc9d757048efb'),
}
SIZES = {'EUR': 503, 'EAS': 504}
RANKS = [*range(1, 26), 28]


def read_slice(name, offline):
    path = RAW / 'phase3_lmod1' / name
    filename, start, end, digest = SLICES[name]
    return verified_range(path, BASE + filename, start, end, digest, offline)


def verified_range(path, url, start, end, digest, offline):
    """Read a pinned inclusive byte interval, verifying both downloads and cache hits."""
    if path.exists() or offline:
        data = path.read_bytes()
    else:
        data = subprocess.check_output([which('curl') or 'curl.exe', '-fsSL', '--retry', '2',
                                        '--max-time', '120', '--max-filesize', str(end - start + 1),
                                        '--range', f'{start}-{end}', url])
    if len(data) != end - start + 1 or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'Unexpected reference data: {path.name}')
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return data


def targets(offline):
    """Recover original positions from the submitted GRCh37 identifier, not a fixed lift offset."""
    region = unique((r for r in rows(DATA / 'acquisition/regions.tsv') if r['locus'] == TARGET[0]), TARGET)
    source = defaultdict(list)
    for r in source_rows(GWAS, region, offline):
        source[variant(r, 'gwas')].append(r)
    selected = {}
    for r in rows(OUT / 'lmod1_coverage.tsv'):
        rank = int(r['rank'])
        if rank not in RANKS:
            continue
        raw = unique(source[r['key']], r['key'])
        chrom_pos, alleles = raw['Variant_id'].split('_')
        chrom, pos = chrom_pos.split(':')
        if (rank in selected or chrom != '1' or raw['hm_code'] != '10'
                or r['status'] != ('position_absent' if rank <= 24 else 'shared')
                or any(raw[f] != r[f] for f in ('rsid', 'effect_allele', 'other_allele'))
                or set(alleles.split('/')) != {r['effect_allele'], r['other_allele']}):
            raise ValueError(f'Inconsistent GWAS target: {rank}')
        selected[rank] = dict(rank=rank, rsid=r['rsid'], key_grch38=r['key'],
                              variant_grch37=raw['Variant_id'], pos=int(pos),
                              effect_allele=r['effect_allele'], other_allele=r['other_allele'])
    if sorted(selected) != RANKS or len({t['pos'] for t in selected.values()}) != len(RANKS):
        raise ValueError('Expected 26 distinct LMOD1 targets')
    if (selected[25]['rsid'], selected[28]['rsid']) != ('rs12137232', 'rs4494199'):
        raise ValueError('Unexpected comparison variants')
    return selected


def sample_panel(offline):
    return [line.split('\t') for line in read_slice('samples.panel', offline).decode().splitlines()[1:]]


def populations(offline, *, vcf_header=None):
    panel = sample_panel(offline)
    names = [r[0] for r in panel]
    if vcf_header is None:
        vcf_header = read_slice('header.bgz', offline)
    header = gzip.decompress(vcf_header).decode().splitlines()
    columns = unique((line for line in header if line.startswith('#CHROM\t')), 'VCF header')
    if len(set(names)) != 2504 or len(names) != 2504 or names != columns.split('\t')[9:]:
        raise ValueError('VCF samples and panel differ')
    indices = {pop: [i for i, r in enumerate(panel) if r[2] == pop] for pop in SIZES}
    if any(len(indices[p]) != SIZES[p] for p in SIZES):
        raise ValueError('Unexpected reference sample counts')
    return indices


def reference_rows(data, wanted, *, chromosome=b'1'):
    by_pos = defaultdict(list)
    with gzip.GzipFile(fileobj=io.BytesIO(data)) as stream:
        next(stream)  # The first and last VCF records cross the slice boundaries.
        for line in stream:
            if not line.endswith(b'\n'):
                continue
            chrom, pos, _ = line.split(b'\t', 2)
            if chrom != chromosome:
                raise ValueError('Unexpected chromosome')
            if int(pos) in wanted:
                by_pos[int(pos)].append(line.decode().rstrip('\n').split('\t'))
    return by_pos


def effect_counts(target, fields, indices):
    ref, alt = fields[3:5]
    if (len(fields) != 2504 + 9 or fields[6] != 'PASS' or fields[8] != 'GT'
            or {ref, alt} != {target['effect_allele'], target['other_allele']}):
        raise ValueError(f"Unexpected genotype record or allele pair at {target['pos']}")
    info = dict(x.split('=', 1) for x in fields[7].split(';') if '=' in x)
    genotypes = fields[9:]
    if not set(genotypes) <= {'0|0', '0|1', '1|0', '1|1'}:
        raise ValueError('Expected complete, phased biallelic genotypes')
    if int(info['AN']) != 2 * len(genotypes) or int(info['AC']) != sum(g.count('1') for g in genotypes):
        raise ValueError('VCF total counts disagree')
    for pop, members in indices.items():
        n = 2 * len(members)
        ac = sum(genotypes[i].count('1') for i in members)
        if not abs(ac / n - float(info[pop + '_AF'])) <= 0.00005:
            raise ValueError(f'VCF frequency mismatch: {pop}')
        yield pop, ac if target['effect_allele'] == alt else n - ac


def max_r2(a, b, n):
    """Maximum haplotype r² at fixed allele counts (VanLiere & Rosenberg, equations 2–5)."""
    if not (0 <= a <= n and 0 <= b <= n and n > 0):
        raise ValueError('Invalid allele counts')
    denominator = a * b * (n - a) * (n - b)
    if not denominator:
        return None
    endpoints = max(0, a + b - n), min(a, b)
    return max((n * joint - a * b) ** 2 for joint in endpoints) / denominator


def audit(offline):
    selected = targets(offline)
    indices = populations(offline)
    records = reference_rows(read_slice('chr1.bgz', offline), {r['pos'] for r in selected.values()})
    result, counts = [], {}
    for rank, r in selected.items():
        # Fail on missing or ambiguous sites. Only observed rows can be monomorphic.
        row = unique(records[r['pos']], r['variant_grch37'])
        counts[rank] = dict(effect_counts(r, row, indices))
    for rank in RANKS:
        r = selected[rank]
        for pop, members in indices.items():
            n, ac = 2 * len(members), counts[rank][pop]
            bounds = {}
            for other in (25, 28):
                limit = max_r2(ac, counts[other][pop], n) if rank <= 24 else None
                bounds['max_r2_' + selected[other]['rsid']] = 'NA' if limit is None else f'{limit:.10g}'
            result.append(dict(**r, panel=pop, allele_count=ac, allele_number=n, panel_eaf=f'{ac/n:.8f}',
                               status='polymorphic' if 0 < ac < n else 'monomorphic', **bounds))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    args = parser.parse_args()
    result = audit(offline=args.source == 'cached')
    write_tsv(OUT / 'lmod1_reference.tsv', result)
    for pop in SIZES:
        ranks = [r for r in result if r['panel'] == pop and r['rank'] <= 24]
        print(pop, sum(r['status'] == 'polymorphic' for r in ranks), 'polymorphic among', len(ranks))
