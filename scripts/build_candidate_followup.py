"""Join preserved candidate evidence to curated literature, offline and without refitting."""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SELECTED_TIER = 'A_conditional_prior_stable'
TIERS = (SELECTED_TIER, 'B_baseline_prior_sensitive', 'C_permissive_prior_only',
         'D_no_threshold_support', 'E_data_unavailable')
CANDIDATE_FIELDS = '''gene_id gene_symbol evidence_tier classification target_tissues
analyzed_groups prior_stable_tissues baseline_supported_tissues representative_tissue
representative_locus representative_PP_H4_baseline representative_PP_H4_min
representative_PP_H4_max representative_PP_H3 representative_key representative_rsids
representative_effect_allele representative_other_allele representative_beta_gwas
representative_beta_eqtl representative_snp_pp_given_H4 representative_direction
supported_groups_direction_discordant representative_n_shared
representative_fraction_eqtl_shared representative_peak_absence_reason review_flags
initial_lead_variants interpretation'''.split()
GROUP_FIELDS = '''locus gene_id gene_symbol tissue n_shared PP_H4_baseline PP_H3_baseline
PP_H0_baseline PP_H1_baseline PP_H2_baseline PP_H4_min PP_H4_max category
fraction_gwas_shared fraction_eqtl_shared covered_bins_of_10 missing_region_leads
strongest_clean_gwas_key strongest_clean_gwas_p strongest_clean_gwas_in_shared
strongest_clean_eqtl_key strongest_clean_eqtl_p strongest_clean_eqtl_in_shared
prior_adjusted plot evidence_tier gwas_peak_absence_reason eqtl_peak_absence_reason
review_flags representative_key representative_rsids effect_allele other_allele
beta_gwas beta_eqtl_aligned representative_snp_pp_given_H4 representative_direction'''.split()
PAPER_FIELDS = '''gene_symbol paper_status paper_table paper_lead_rsids paper_evidence
source_url doi scope_note'''.split()
REVIEW_FIELDS = CANDIDATE_FIELDS + PAPER_FIELDS[1:] + [
    'prior_stable_group_count', 'paper_representative_rsids_shared',
    'paper_representative_rsid_overlap']
INPUTS = ('results/final/candidates.tsv', 'results/final/candidate_groups.tsv',
          'data/curated/crc_finemapping_2024.tsv')
CAUTION = ('Exploratory associations conditional on shared variants, not causal confirmation. '
           'Colon tissues share donors and are not independent replication. '
           'Absence from a curated paper table is not evidence of novelty. '
           'rsID overlap records exact aliases only; it does not establish independent validation.')


def read_table(path, required):
    data = path.read_bytes()
    reader = csv.reader(io.StringIO(data.decode('utf-8-sig'), newline=''), delimiter='\t')
    header = next(reader, [])
    if len(header) != len(set(header)) or not all(header):
        raise ValueError(f'{path.name}: duplicate or empty column names')
    missing = sorted(set(required) - set(header))
    if missing:
        raise ValueError(f'{path.name}: missing columns: {", ".join(missing)}')
    rows = []
    for number, values in enumerate(reader, 2):
        if len(values) != len(header):
            raise ValueError(f'{path.name}: field count mismatch at line {number}')
        rows.append(dict(zip(header, values)))
    if not rows:
        raise ValueError(f'{path.name}: empty input')
    return rows, hashlib.sha256(data).hexdigest()


def number(row, field, low=None, high=None):
    try:
        value = float(row[field])
    except ValueError:
        raise ValueError(f'{row.get("gene_id", "row")}: invalid {field}') from None
    if not math.isfinite(value) or (low is not None and value < low) or (high is not None and value > high):
        raise ValueError(f'{row.get("gene_id", "row")}: invalid {field}')
    return value


def count(row, field, minimum=0, maximum=None):
    try:
        value = int(row[field])
    except ValueError:
        raise ValueError(f'{row.get("gene_id", "row")}: invalid {field}') from None
    if value < minimum or (maximum is not None and value > maximum):
        raise ValueError(f'{row.get("gene_id", "row")}: invalid {field}')
    return value


def tokens(value):
    return {part.strip() for part in value.split(';') if part.strip()}


def keyed(rows, fields, label):
    result = {}
    for row in rows:
        key = tuple(row[field] for field in fields)
        if not all(key) or key in result:
            raise ValueError(f'{label}: empty or duplicate key {key}')
        result[key] = row
    return result


def validate(genes, groups, papers):
    parents = keyed(genes, ('gene_id',), 'candidates')
    keyed(groups, ('locus', 'gene_id', 'tissue'), 'candidate groups')
    by_gene = defaultdict(list)
    for row in genes + groups:
        if row['evidence_tier'] not in TIERS or not row['gene_symbol']:
            raise ValueError(f'{row["gene_id"]}: invalid evidence tier or gene symbol')
    for row in groups:
        parent = parents.get((row['gene_id'],))
        if parent is None or row['gene_symbol'] != parent['gene_symbol']:
            raise ValueError(f'{row["gene_id"]}: orphan or mismatched gene in candidate groups')
        by_gene[row['gene_id']].append(row)
        n = count(row, 'n_shared')
        if row['evidence_tier'] == TIERS[-1]:
            if n or any(row[field] for field in ('PP_H4_baseline', 'PP_H4_min', 'PP_H4_max')):
                raise ValueError(f'{row["gene_id"]}: unavailable group has analyzed evidence')
            continue
        if not n:
            raise ValueError(f'{row["gene_id"]}: analyzed group has no shared SNPs')
        posterior = [number(row, f'PP_H{i}_baseline', 0, 1) for i in range(5)]
        if abs(math.fsum(posterior) - 1) > 1e-10:
            raise ValueError(f'{row["gene_id"]}: baseline posterior probabilities do not sum to 1')
        minimum = number(row, 'PP_H4_min', 0, 1)
        maximum = number(row, 'PP_H4_max', 0, 1)
        if not minimum <= posterior[4] <= maximum:
            raise ValueError(f'{row["gene_id"]}: inconsistent PP_H4 prior range')
        for field in ('fraction_gwas_shared', 'fraction_eqtl_shared', 'representative_snp_pp_given_H4'):
            number(row, field, 0, 1)
        count(row, 'covered_bins_of_10', maximum=10)
        for trait in ('gwas', 'eqtl'):
            if number(row, f'strongest_clean_{trait}_p', 0, 1) == 0:
                raise ValueError(f'{row["gene_id"]}: strongest {trait} p must be positive')
            if row[f'strongest_clean_{trait}_in_shared'] not in ('True', 'False'):
                raise ValueError(f'{row["gene_id"]}: invalid strongest {trait} shared flag')
        beta_g = number(row, 'beta_gwas')
        beta_e = number(row, 'beta_eqtl_aligned')
        direction = ('zero_effect' if beta_g == 0 or beta_e == 0 else
                     'concordant' if (beta_g > 0) == (beta_e > 0) else 'discordant')
        if row['representative_direction'] != direction:
            raise ValueError(f'{row["gene_id"]}: inconsistent representative direction')
    for row in genes:
        children = by_gene[row['gene_id']]
        if not children or row['evidence_tier'] != min((g['evidence_tier'] for g in children), key=TIERS.index):
            raise ValueError(f'{row["gene_id"]}: missing groups or inconsistent parent evidence tier')
        analyzed = [g for g in children if g['evidence_tier'] != TIERS[-1]]
        if count(row, 'analyzed_groups') != len(analyzed):
            raise ValueError(f'{row["gene_id"]}: analyzed_groups count mismatch')
        for field, expected in (
                ('target_tissues', {g['tissue'] for g in children}),
                ('prior_stable_tissues', {g['tissue'] for g in children if g['evidence_tier'] == SELECTED_TIER}),
                ('baseline_supported_tissues', {g['tissue'] for g in children if g['evidence_tier'] in TIERS[:2]})):
            if tokens(row[field]) != expected:
                raise ValueError(f'{row["gene_id"]}: {field} group mismatch')
        if not analyzed:
            continue
        representatives = [g for g in children if (g['locus'], g['tissue']) ==
                           (row['representative_locus'], row['representative_tissue'])]
        if len(representatives) != 1:
            raise ValueError(f'{row["gene_id"]}: missing representative group')
        representative = representatives[0]
        pairs = {'PP_H4_baseline': 'PP_H4_baseline', 'PP_H4_min': 'PP_H4_min',
                 'PP_H4_max': 'PP_H4_max', 'PP_H3': 'PP_H3_baseline', 'key': 'representative_key',
                 'rsids': 'representative_rsids', 'effect_allele': 'effect_allele',
                 'other_allele': 'other_allele', 'beta_gwas': 'beta_gwas', 'beta_eqtl': 'beta_eqtl_aligned',
                 'snp_pp_given_H4': 'representative_snp_pp_given_H4', 'direction': 'representative_direction',
                 'n_shared': 'n_shared', 'fraction_eqtl_shared': 'fraction_eqtl_shared',
                 'peak_absence_reason': 'gwas_peak_absence_reason'}
        for suffix, child_field in pairs.items():
            if row['representative_' + suffix] != representative[child_field]:
                raise ValueError(f'{row["gene_id"]}: representative {suffix} mismatch')
    selected = [row for row in genes if row['evidence_tier'] == SELECTED_TIER]
    if not selected:
        raise ValueError('No prior-stable candidates selected')
    keyed(selected, ('gene_symbol',), 'selected candidate symbols')
    literature = keyed(papers, ('gene_symbol',), 'curated paper')
    if set(literature) != {(row['gene_symbol'],) for row in selected}:
        raise ValueError('Curated paper coverage must match selected candidate symbols exactly')
    for row in papers:
        if any(not row[field].strip() for field in ('paper_status', 'source_url', 'doi', 'scope_note')):
            raise ValueError(f'{row["gene_symbol"]}: incomplete curated paper provenance or evidence')
    return selected, literature, by_gene


def tsv_text(rows, fields):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def build(root):
    tables = [read_table(root / path, fields) for path, fields in
              zip(INPUTS, (CANDIDATE_FIELDS, GROUP_FIELDS, PAPER_FIELDS))]
    genes, groups, papers = [table[0] for table in tables]
    selected, literature, by_gene = validate(genes, groups, papers)
    candidate_review = []
    for row in sorted(selected, key=lambda r: (r['gene_symbol'], r['gene_id'])):
        paper = literature[(row['gene_symbol'],)]
        shared = tokens(paper['paper_lead_rsids']) & tokens(row['representative_rsids'])
        candidate_review.append(dict(row, **{field: paper[field] for field in PAPER_FIELDS[1:]},
            prior_stable_group_count=sum(g['evidence_tier'] == SELECTED_TIER for g in by_gene[row['gene_id']]),
            paper_representative_rsid_overlap=str(bool(shared)),
            paper_representative_rsids_shared=';'.join(sorted(shared))))
    group_review = sorted((g for g in groups if g['evidence_tier'] == SELECTED_TIER),
                          key=lambda r: (r['gene_symbol'], r['gene_id'], r['locus'], r['tissue']))
    summary = dict(schema_version=1, status='offline_followup_review_built', selected_tier=SELECTED_TIER,
        counts=dict(source_candidates=len(genes), source_groups=len(groups), curated_genes=len(papers),
                    selected_genes=len(candidate_review), selected_groups=len(group_review)),
        inputs=[dict(path=path, sha256=table[1]) for path, table in zip(INPUTS, tables)],
        schemas={'candidate_review.tsv': REVIEW_FIELDS, 'group_review.tsv': GROUP_FIELDS}, caution=CAUTION)
    contents = {'candidate_review.tsv': tsv_text(candidate_review, REVIEW_FIELDS),
                'group_review.tsv': tsv_text(group_review, GROUP_FIELDS),
                'summary.json': json.dumps(summary, indent=2, ensure_ascii=False, sort_keys=True) + '\n'}
    destination = root / 'results/followup'
    destination.mkdir(parents=True, exist_ok=True)
    for name, content in contents.items():
        (destination / name).write_text(content, encoding='utf-8', newline='')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT, help='Project root (default: script parent project)')
    args = parser.parse_args()
    try:
        summary = build(args.root)
    except (OSError, ValueError) as error:
        parser.exit(2, f'error: {error}\n')
    print(json.dumps(summary['counts'], sort_keys=True))


if __name__ == '__main__':
    main()
