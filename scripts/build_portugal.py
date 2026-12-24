"""Rebuild the aggregate Portuguese cohort from GEO and Illumina (GRCh37).

Usage: python scripts/build_portugal.py GSE129663_series_matrix.txt.gz human660w-quad_v1_h.csv
Only pooled allele counts and quality metrics are written. No network access.
"""
import argparse
import base64
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MATRIX = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129663/matrix/GSE129663_series_matrix.txt.gz'
CHIP = ('https://support.illumina.com/content/dam/illumina-support/documents/'
        'downloads/productfiles/human660w-quad/human660w-quad_v1_h.csv')
CHIP_HASH = 'a0790ab61859ea8d72997c0a8b4039911f36108a028f8cebce8f81747e0092c4'
COHORT = 'Portugal_GSE129663'
N = 10
MIN_CALLED = 8


def code_pair(row, locus):
    """Illumina [A/B] in assay order, oriented to the forward genomic strand."""
    chrom, pos, first, second = locus
    if (row['Chr'], row['MapInfo'], row['GenomeBuild']) != (str(chrom), str(pos), '37.1'):
        return 'position'
    if row['Intensity_Only'] != '0':
        return 'intensity_only'
    alleles = row['SNP']
    if alleles not in ('[A/C]', '[A/G]', '[T/C]', '[T/G]') or row['RefStrand'] not in ('+', '-'):
        return 'ambiguous'
    pair = alleles[1] + alleles[3]
    if row['RefStrand'] == '-':
        pair = pair.translate(str.maketrans('ACGT', 'TGCA'))
    if pair == first + second:
        return 'direct'
    if pair == second + first:
        return 'swapped'
    return 'mismatch'


def assay(chip, targets):
    with chip.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != CHIP_HASH:
            raise ValueError('Expected Human660W-Quad v1 H')
    found = {}
    with chip.open(encoding='utf-8-sig', newline='') as f:
        for line in f:
            if line.strip() == '[Assay]':
                break
        for row in csv.DictReader(f):
            if row['IlmnID'].startswith('['):
                break
            rs = row['Name']
            if rs in targets:
                if rs in found:
                    raise ValueError('Duplicate assay marker')
                found[rs] = code_pair(row, targets[rs])
    return found


def extract(matrix, mapping, index):
    with gzip.open(matrix, 'rt', encoding='utf-8', newline='') as f:
        reader = csv.reader(f, delimiter='\t')
        selected = []
        for row in reader:
            if not row:
                continue
            if row[0] == '!Sample_characteristics_ch1':
                selected.extend(j for j, v in enumerate(row) if v == 'geographical region: Portugal')
            if row[0] == '!series_matrix_table_begin':
                break
        header = next(reader)
        if (len(selected) != N or {header[j] for j in selected} !=
                {f'GSM{i}' for i in range(3719156, 3719166)}):
            raise ValueError('Unexpected Portuguese sample selection')
        calls = np.full((len(index), N), -1, dtype=np.int8)
        qc, seen = Counter(), set()
        for row in reader:
            if not row:
                continue
            rs = row[0]
            if rs not in mapping:
                continue
            if rs in seen:
                raise ValueError('Duplicate GEO marker')
            seen.add(rs)
            kind = mapping[rs]
            qc[kind] += 1
            if kind in ('direct', 'swapped'):
                codes = {'AA': 2, 'AB': 1, 'BB': 0, 'NC': -1}
                values = np.array([codes[row[j]] for j in selected])
                if kind == 'swapped':
                    values = np.where(values < 0, -1, 2 - values)
                calls[index[rs]] = values
    return calls, qc


def build(matrix, chip):
    folder = ROOT/'referencias'
    parent = json.loads((folder/'manifesto.json').read_text())
    path = folder/'painel_contagens.npz'
    if hashlib.sha256(path.read_bytes()).hexdigest() != parent['panel_sha256']:
        raise ValueError('Panel integrity check failed')
    with np.load(path, allow_pickle=False) as z:
        ids, chrom, pos, a1, a2 = (z[k] for k in ('rsid','chr','pos','a1','a2'))
    index = {k: i for i, k in enumerate(ids)}
    if len(index) != len(ids):
        raise ValueError('Duplicate panel marker')
    mapping = assay(chip, dict(zip(ids, zip(chrom, pos, a1, a2))))
    calls, qc = extract(matrix, mapping, index)
    matched = qc['direct'] + qc['swapped']
    per_person = (calls >= 0).sum(axis=0)
    keep = (calls >= 0).sum(axis=1) >= MIN_CALLED
    if (matched != 14131 or per_person.min() < .98 * matched or keep.sum() != 14122
            or set(chrom[keep]) != set(range(1, 23))):
        raise ValueError('Review changed coverage before publishing')
    pairs = []
    for j in range(N):
        for k in range(j):
            a, b = calls[keep, j], calls[keep, k]
            valid = (a >= 0) & (b >= 0)
            pairs.append(float((a[valid] == b[valid]).mean()))
    if max(pairs) >= .95:
        raise ValueError('Possible duplicate')
    calls[~keep] = -1
    counts = np.column_stack((calls.clip(min=0).sum(1), (calls >= 0).sum(1)))
    raw = counts.astype(np.uint8).tobytes()
    entry = dict(id=COHORT, label='Portugal', region='Europeu', n=N, ploidy=2,
                 country='Portugal', source='Tamm et al. (2019), GEO GSE129663',
                 doi='10.1038/s41598-019-49901-8', compatible_snps=int(keep.sum()))
    doc = dict(parent_panel_sha256=parent['panel_sha256'], source_bed_sha256=parent['bed_sha256'],
               marker_count=len(ids), cohorts=[entry], matrix=MATRIX, platform='GPL8888',
               manifest_url=CHIP, manifest_sha256=CHIP_HASH, build='GRCh37',
               qc=dict(shared_ids=sum(qc.values()), **qc, min_called=MIN_CALLED,
                       excluded_low_support=int(matched-keep.sum()), shared_calls=int(counts[:,1].sum()),
                       per_person_called_range=[int(per_person.min()), int(per_person.max())],
                       max_pair_concordance=round(max(pairs), 6),
                       markers_per_autosome=np.bincount(chrom[keep].astype(int))[1:].tolist()),
               data_encoding='base64(zlib(uint8 A1 count, called people))',
               data_sha256=hashlib.sha256(raw).hexdigest(),
               data=base64.b64encode(zlib.compress(raw, 9)).decode('ascii'))
    (folder/'portugal_counts.json').write_text(json.dumps(doc, ensure_ascii=False, indent=2)+'\n')
    print(doc['data_sha256'], doc['qc'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix', type=Path)
    parser.add_argument('chip', type=Path)
    args = parser.parse_args()
    build(args.matrix, args.chip)
