"""Compare missing peaks and regional leads with the CRC GWAS supplementary tables."""
import argparse
import re
from collections import defaultdict
from pathlib import Path
from shutil import which
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from acquire_regional_sumstats import RAW, SOURCES
from audit_candidate_peaks import DATA, OUT, unique
from audit_lmod1_coverage import GWAS, TARGET
from audit_previous_stages import variant
from harmonize_regional_sumstats import key
from lib_remote_tabix import RemoteTabix
from report_real_coloc import rows, sha, write_tsv

WORKBOOK = '8c01f6ace7542e30debbe37a69830a088c4d10e86bb18b06f2fd5cbaf37e8558'
INDEX = 'a4d053d459fefe96ccc54a1705b214bdf03953a4b61134f5b73241bfdea553aa'
RSID = re.compile(r'(?<![a-z0-9])rs[0-9]+(?![a-z0-9])', re.I)


def supplement(path):
    """Only this workbook has the fixed sheet order, cell types and ranges below."""
    if sha(path) != WORKBOOK:
        raise ValueError('Unexpected supplementary workbook SHA-256')
    hits, positions, tables = defaultdict(list), defaultdict(list), {}
    with ZipFile(path) as book:
        strings = [''.join(si.itertext()) for si in ET.fromstring(book.read('xl/sharedStrings.xml'))]
        for i in range(1, 22):
            sheet = ET.fromstring(book.read(f'xl/worksheets/sheet{i}.xml'))
            for row in sheet.findall('.//{*}row'):
                n = int(row.get('r'))
                data = {}
                for cell in row.findall('{*}c'):
                    address = cell.get('r')
                    value = cell.findtext('{*}v', '')
                    if cell.get('t') == 's':
                        value = strings[int(value)]
                    data[address.rstrip('0123456789')] = value.strip()
                    for rsid in RSID.findall(value.lower()):
                        hits[rsid].append(f'ST{i}!{address}')
                if i in (2, 3, 4) and data:
                    tables[i, n] = data
                # Screen even position-only matches on other chromosomes for manual review.
                if (i == 2 and 5 <= n <= 54) or (i == 3 and 6 <= n <= 55):
                    positions[data['C'].replace(',', '')].append(f'ST{i}!C{n}')
                if i == 4 and 4 <= n <= 208:
                    positions[data['C'].split('_')[0].split(':')[1]].append(f'ST4!C{n}')
                    positions[data['B']].append(f'ST4!B{n}')
    return hits, positions, tables


def selected():
    peaks = {r['locus']: (r['peak_rsid'], r['peak_key']) for r in rows(OUT / 'candidate_peak_qc.tsv')}
    missing = {(locus, rid): (k, 1) for locus, (rid, k) in peaks.items()}
    for r in rows(OUT / 'lmod1_coverage.tsv'):
        if int(r['rank']) <= 24:
            if r['status'] != 'position_absent':
                raise ValueError('LMOD1 coverage has changed')
            missing[TARGET[0], r['rsid']] = r['key'], int(r['rank'])
    leads = {(r['locus'], r['lead_rsids']) for r in rows(DATA / 'acquisition/regions.tsv')
             if r['locus'] in peaks}
    if len(missing) != 31 or len(leads) != 8 or len({rid for _, rid in missing.keys() | leads}) != 39:
        raise ValueError('Unexpected missing variants or regional controls')
    return missing, leads


def verify_lead(raw, st4):
    # ST4 B13 disagrees with C13. Compare the full submitted identifier, not B alone.
    if (st4['C'], st4['D'], st4['E'], st4['F']) != (
            raw['Variant_id'], raw['rsid'], raw['effect_allele'], raw['other_allele']):
        raise ValueError(f"ST4 variant or allele mismatch: {raw['rsid']}")
    if not float(st4['G']) * float(raw['beta']) > 0:
        raise ValueError(f"ST4 effect direction mismatch: {raw['rsid']}")


def audit(path, offline):
    hits, positions, tables = supplement(path)
    missing, leads = selected()
    src = RemoteTabix(SOURCES[GWAS], RAW / 'peak_validation' / GWAS, offline=offline,
                      curl=which('curl') or 'curl.exe')
    header = src.get_header().lstrip('#').split('\t')
    if src.manifest['index']['sha256'] != INDEX:
        raise ValueError('Unexpected GCST90129505 index SHA-256')
    pending = missing.keys() | leads
    for r in rows(DATA / 'acquisition/gwas.regional.tsv.gz'):
        pair = r['locus'], r['source_rsid']
        if pair not in missing and pair not in leads:
            continue
        pending.remove(pair)
        rid, k = pair[1], key(r)
        lines = src.fetch(r['chr'], int(r['pos']), int(r['pos']))
        records = (dict(zip(header, line.split('\t'), strict=True)) for line in lines)
        raw = unique((a for a in records if variant(a, 'gwas') == k), k)
        if r['build'] != 'GRCh38' or raw['rsid'] != rid or any(
                r[f] != raw[f] for f in ('effect_allele', 'other_allele', 'beta')):
            raise ValueError(f'Regional GWAS mismatch: {rid}')
        submitted = raw['Variant_id'].replace('_', ':').replace('/', ':')
        # The submitted rs_id may be a coordinate key or a literal rsID (rs11692435).
        if raw['rs_id'] not in (submitted, rid) or raw['effect_allele_frequency'] != 'NA':
            raise ValueError(f'Review submitted coordinates or frequency: {rid}')
        pos = submitted.split(':')[1]
        st2, st3, st4 = {}, {}, {}
        if pair in missing:
            if missing[pair][0] != k or hits[rid] or positions[pos]:
                raise ValueError(f'Review missing variant: {rid} {hits[rid]} {positions[pos]}')
        else:
            st4 = unique((d for (i, _), d in tables.items() if i == 4 and d.get('D') == rid), rid)
            verify_lead(raw, st4)
            if rid == 'rs12137232':
                st2, st3 = tables[2, 7], tables[3, 8]
                if not (st2['A'] == st3['A'] == rid and st2['C'] == st3['C'].replace(',', '') == pos
                        and st3['D'] == raw['other_allele'] + '/' + raw['effect_allele']):
                    raise ValueError('LMOD1 ST2/ST3 mismatch')
        yield dict(locus=r['locus'], role='lead' if pair in leads else 'missing',
                   missing_rank=missing[pair][1] if pair in missing else 'NA', rsid=rid,
                   key_grch38=k, variant_grch37=raw['Variant_id'], effect_allele=r['effect_allele'],
                   beta=r['beta'], eaf=raw['effect_allele_frequency'], rsid_cells=','.join(hits[rid]) or 'NA',
                   st4_pos=st4.get('B', 'NA'), st4_beta=format(float(st4['G']), 'g') if st4 else 'NA',
                   st2_average_info=format(float(st2['G']), 'g') if st2 else 'NA',
                   st2_n_studies=st2.get('H', 'NA'), st3_risk_allele=st3['D'][0] if st3 else 'NA',
                   st3_raf_eur=st3.get('E', 'NA'), st3_raf_eas=st3.get('F', 'NA'))
    if pending:
        raise ValueError(f'Missing regional rows: {pending}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('workbook', type=Path)
    parser.add_argument('--source', choices=['online', 'cached'], required=True)
    args = parser.parse_args()
    results = list(audit(args.workbook, args.source == 'cached'))
    write_tsv(OUT / 'gwas_supplement.tsv', results)
    print(len(results), 'variants,', sum(r['rsid_cells'] != 'NA' for r in results), 'with rsID hits')
