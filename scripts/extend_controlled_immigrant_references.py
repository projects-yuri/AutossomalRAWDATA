"""Import a fixed four-person German subset for the controlled-immigrant preset.

Run with the original GSE73996 SIBERIA prefix and hg18ToHg19 chain, as for
extend_german_references.py. Selection is SHA-256 ordering of public sample IDs
with a fixed seed, independent of genotypes, ancestry estimates or user RAWs.
The subset overlaps German_GSE73996 and must never be pooled with its parent.
Only aggregate observed counts are written; existing panel columns are intact.
"""
from pathlib import Path
import hashlib
import json
import sys
import tempfile

import pandas as pd
from extend_german_references import HASHES, CHAIN_SHA256, GERMAN_IDS, harmonize_rows
from import_plink_reference import ROOT, append_groups

SEED = 'controlled-immigrants-v1'
POPULATION = 'German_Controlled4_GSE73996'
PARENT = 'German_GSE73996'


def select_ids(ids):
    if len(ids) != len(set(ids)) or len(ids) < 4:
        raise ValueError('Expected distinct public reference IDs')
    return sorted(ids, key=lambda x: hashlib.sha256((SEED + ':' + x).encode()).hexdigest())[:4]


def extend(prefix, chain):
    from pyliftover import LiftOver
    prefix, chain = Path(prefix).resolve(), Path(chain).resolve()
    for ext, expected in HASHES.items():
        if hashlib.sha256(prefix.with_suffix('.' + ext).read_bytes()).hexdigest() != expected:
            raise ValueError('Unexpected GSE73996 source: ' + ext)
    if hashlib.sha256(chain.read_bytes()).hexdigest() != CHAIN_SHA256:
        raise ValueError('Unexpected assembly conversion chain')
    selected = select_ids(GERMAN_IDS)
    lifter = LiftOver(str(chain))
    bim = pd.read_csv(prefix.with_suffix('.bim'), sep=r'\s+', header=None, dtype=str)
    with tempfile.TemporaryDirectory() as temp:
        lifted = Path(temp) / 'reference_b37'
        for ext in ('bed', 'fam'):
            lifted.with_suffix('.' + ext).symlink_to(prefix.with_suffix('.' + ext))
        with lifted.with_suffix('.bim').open('w') as stream:
            for row in harmonize_rows(bim.itertuples(index=False, name=None), lifter.convert_coordinate):
                stream.write('\t'.join(row) + '\n')
        append_groups(lifted, [dict(id=POPULATION, label='German — controlled subset (4)',
            region='Europeu', individuals=selected)], dict(
            doi='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73996',
            name='Fixed German subset for controlled-immigrant comparisons',
            source_sha256=HASHES, chain_sha256=CHAIN_SHA256,
            selection=dict(method='first four SHA-256(seed + colon + public ID)', seed=SEED,
                public_ids=selected, eligible_n=22, genotype_independent=True),
            build_conversion='hg18 to hg19; unique chain mapping + exact rsID/chr/position agreement',
            subset_of=PARENT, note='Not independent of parent; never combine in one model. Missing loci stay uncalled.'))
    folder = ROOT / 'referencias'
    catalog = json.loads((folder / 'populacoes.json').read_text())
    next(p for p in catalog if p['id'] == POPULATION).update(subset_of=PARENT,
        selection_seed=SEED, selection_method='deterministic SHA-256 public-ID ordering; no genotype selection')
    (folder / 'populacoes.json').write_text(json.dumps(catalog, ensure_ascii=False, indent=2))
    pd.DataFrame(catalog).to_csv(folder / 'populacoes.csv', index=False)
    path = folder / 'manifesto.json'
    manifest = json.loads(path.read_text())
    manifest['version'] = '1.21.0'
    manifest['notes'].append('German_Controlled4_GSE73996 is a four-person subset of German_GSE73996, not four new independent participants. These two populations cannot enter the same model.')
    path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    extend(sys.argv[1], sys.argv[2])
