"""Reproduce broad-group-only support from pinned public ISOGG placements.

Usage: python scripts/extend_y_major_references.py /path/isogg_positions_hg19.txt
The source is Yleaf commit 063f17e5882a9b85179bac8c229153f57cb51a8f,
yleaf/data/hg19/isogg_positions_hg19.txt. No individual RAW is an input.
"""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

SOURCE_SHA256 = 'e7618742e240b114948a5e8a67ed84bbbdee832195428b760eb38cf9af464409'
ROOT = Path(__file__).resolve().parents[1] / 'referencias' / 'haplogrupos'


def extend(source):
    raw = Path(source).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError('Source does not match the pinned Yleaf hg19 snapshot')
    path = ROOT / 'y.json.gz'
    data = json.loads(gzip.decompress(path.read_bytes()))
    index = {node[0]: i for i, node in enumerate(data['nodes'])}
    rows = set()
    for line in raw.decode().splitlines():
        columns = line.split('\t')
        if len(columns) != 7:
            continue
        chrom, marker, group, position, mutation, ancestral, derived = columns
        if not group.endswith('~'):
            continue
        # Approximate subclades are never normalized into terminal placements.
        # Project only conventional single-letter major groups, excluding
        # composite backbone groups (BT, CT, etc.) and the complex A backbone.
        major = re.fullmatch(r'([B-T])(?:[0-9][A-Za-z0-9]*)?~', group)
        if not major or major[1] not in index:
            continue
        pos = int(position)
        if not 2649520 < pos < 59034050 or ancestral not in 'ACGT' or derived not in 'ACGT':
            continue
        if len(ancestral) != 1 or len(derived) != 1 or ancestral == derived:
            continue
        rows.add((pos, ancestral, derived, index[major[1]], marker))
    data['approximate_major_markers'] = sorted(rows)
    data['approximate_source_sha256'] = SOURCE_SHA256
    data['approximate_policy'] = ('Approximate ISOGG subclades projected to B-T major groups only; '
                                  'positive calls only; recurrent incompatible positions excluded at classification')
    path.write_bytes(gzip.compress(json.dumps(data, separators=(',', ':')).encode(), mtime=0))
    manifest_path = ROOT / 'manifesto.json'
    manifest = json.loads(manifest_path.read_text())
    manifest.pop('y.json.gz', None)
    manifest['sha256']['y.json.gz'] = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest_path.write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    extend(sys.argv[1])
