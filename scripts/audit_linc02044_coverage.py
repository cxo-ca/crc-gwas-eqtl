"""Measure Phase 3 coverage of the fixed LINC02044 input without subsetting the fits."""
import argparse
import gzip
import io
import math
from collections import defaultdict
from fractions import Fraction
from typing import NamedTuple

from audit_candidate_peaks import DATA, OUT, unique
from audit_linc02044_ld import CACHE, LOCUS, VCF
from audit_linc02044_signals import TISSUES, study_rows
from audit_lmod1_coverage import GWAS, source_rows
from audit_lmod1_reference import effect_counts, populations, verified_range
from audit_previous_stages import variant
from report_real_coloc import labf, logsum, rows, write_tsv


def submitted_position(raw, fit):
    """Match the submitted identifier before using the harmonised effect allele."""
    ref, alt = fit['other_allele'], fit['effect_allele']
    location, alleles = raw['Variant_id'].split('_')
    chrom, pos = location.split(':')
    expected = {'10': f'{ref}/{alt}', '11': f'{alt}/{ref}'}
    if (chrom != '3' or alleles != expected.get(raw['hm_code'])
            or raw['rsid'] != fit['gwas_rsids'] or variant(raw, 'gwas') != fit['key']
            or (raw['other_allele'], raw['effect_allele']) != (ref, alt)
            or any(float(raw[k]) != float(fit[f]) for k, f in (
                ('beta', 'beta_gwas'), ('standard_error', 'se_gwas'), ('p_value', 'p_gwas')))):
        raise ValueError(f"GWAS record mismatch at {fit['key']}")
    return int(pos)


def targets(offline):
    region = unique((r for r in rows(DATA / 'acquisition/regions.tsv') if r['locus'] == LOCUS), LOCUS)
    raw = defaultdict(list)
    for r in source_rows(GWAS, region, offline):
        raw[variant(r, 'gwas')].append(r)
    aligned = {t: [] for t in TISSUES}
    for _, fit in study_rows('harmonization/shared.aligned'):
        aligned[fit['tissue']].append(fit)
    selected = {}
    fields = ('key', 'effect_allele', 'other_allele', 'gwas_rsids', 'gwas_source_row',
              'beta_gwas', 'se_gwas', 'p_gwas', 'eqtl_source_variant')
    for s, t in zip(*aligned.values(), strict=True):
        if any(s[k] != t[k] for k in fields):
            raise ValueError('Tissue input order or GWAS fields differ')
        record = unique(raw[s['key']], s['key'])
        pos = submitted_position(record, s)
        if pos in selected:
            raise ValueError(f'Duplicate GRCh37 position: {pos}')
        selected[pos] = (s, t, record['hm_code'])
    if len(selected) != 3248:
        raise ValueError('Expected 3248 paired variants')
    return selected


class Site(NamedTuple):
    category: str
    # A monomorphic sample has MAF zero. An unresolved record has no frequency.
    maf: dict[str, Fraction] | None = None


def classify(ref, alt, row, indices):
    """Keep unsplit multi-ALT records out of biallelic genotype counts."""
    if ',' in row[4]:
        alts = row[4].split(',')
        if row[3] == ref and alt in alts:
            return Site('multi_exact')
        # A shared right-hand suffix can pad a SNP beside a longer allele.
        if row[3].startswith(ref) and (alt + row[3][1:]) in alts:
            return Site('multi_padded')
        return Site('allele_mismatch')
    if row[3:5] != [ref, alt]:
        return Site('allele_mismatch')
    target = dict(pos=row[1], other_allele=ref, effect_allele=alt)
    variable = []
    maf = {}
    for pop, count in effect_counts(target, row, indices):
        members = indices[pop]
        n = 2 * len(members)
        maf[pop] = Fraction(min(count, n - count), n)
        if maf[pop]:
            if count == len(members) and all(row[9 + i].count('1') == 1 for i in members):
                raise ValueError(f'Constant heterozygous dosage at {row[1]} in {pop}')
            variable.append(pop)
    if len(variable) == 1:
        return Site(variable[0] + '_only', maf)
    return Site('both' if variable else 'neither', maf)


def coverage(block, selected, indices):
    # Stream genotypes. Absence is meaningful only within a fully covered interval.
    status = {}
    first = last = None
    with gzip.GzipFile(fileobj=io.BytesIO(block)) as stream:
        next(stream)  # The byte range cuts across the boundary records.
        for line in stream:
            if not line.endswith(b'\n'):
                continue
            chrom, position, _ = line.split(b'\t', 2)
            pos = int(position)
            if chrom != b'3' or (last is not None and last > pos):
                raise ValueError('Unexpected chromosome or VCF order')
            first, last = first or pos, pos
            if pos not in selected:
                continue
            if pos in status:
                raise ValueError(f'Multiple VCF rows at {pos}')
            s, _, _ = selected[pos]
            status[pos] = classify(s['other_allele'], s['effect_allele'],
                                   line.decode().rstrip('\n').split('\t'), indices)
    if first is None or first >= min(selected) or last <= max(selected):
        raise ValueError('VCF slice does not flank the full input')
    return [status.get(pos, Site('position_absent')) for pos in selected]


def evidence_weights(selected):
    """Normalize each trait and each conditional H4 distribution over the full input."""
    weights = defaultdict(list)
    for s, t, _ in selected.values():
        gw = labf(float(s['beta_gwas']), float(s['se_gwas']), 0.2)
        weights['gwas_abf_share'].append(gw)
        for tissue, r in [('sigmoid', s), ('transverse', t)]:
            eq = labf(float(r['beta_eqtl_aligned']), float(r['se_eqtl']), 0.15 * float(r['sdY']))
            weights[tissue + '_abf_share'].append(eq)
            weights[tissue + '_share_given_h4'].append(gw + eq)
    for k, values in weights.items():
        total = logsum(values)
        weights[k] = [math.exp(v - total) for v in values]
    return weights


def summarize(selected, labels):
    grouped = defaultdict(list)
    for i, ((_, _, code), label) in enumerate(zip(selected.values(), labels, strict=True)):
        grouped[label].append((i, code))
    weights = evidence_weights(selected)
    result = []
    for label, members in sorted(grouped.items()):
        row = dict(category=label, n=len(members), n_hm11=sum(c == '11' for _, c in members))
        for k, values in weights.items():
            share = math.fsum(values[i] for i, _ in members)
            row[k] = f'{share:.12g}'
        result.append(row)
    return result


def reference_sites(selected, offline):
    header = verified_range(CACHE / 'header.bgz', VCF, 0, 9163,
                            '8d9df51d2cc3cf802de54a18186d1199bba657f8fb53f7ca2e5d0e1a5e163439', offline)
    block = verified_range(CACHE / 'ld_coverage.bgz', VCF, 602542840, 608454182,
                           'c8bceafae21f459b214ce1174ffa291c17edd3cc5fcb9013a3486ad87102cb9c', offline)
    return coverage(block, selected, populations(offline, vcf_header=header))


def audit(offline):
    selected = targets(offline)
    return summarize(selected, [site.category for site in reference_sites(selected, offline)])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, choices=['online', 'cached'])
    result = audit(offline=parser.parse_args().source == 'cached')
    write_tsv(OUT / 'linc02044_coverage.tsv', result)
