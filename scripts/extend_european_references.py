"""Add deduplicated modern European references from the authorized HO subset.

Usage: python scripts/extend_european_references.py /path/to/ho_merged_plink
The original BED hash and every marker/allele must match before counts are read.
No ancient Portuguese populations are substituted for modern Portuguese samples.
"""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REQUESTED = [
    ('IberiaV66_Spanish', 'Spanish.DG', 'Spanish — adicionais'),
    ('IberiaV66_Galicia', 'Spanish_Galicia.DG', 'Galician — adicionais'),
    ('IberiaV66_Castilla_y_Leon', 'Spanish_Castilla_y_Leon.DG', 'Castilla y León — adicionais'),
    ('IberiaV66_Extremadura', 'Spanish_Extremadura.DG', 'Extremadura — adicionais'),
    ('English_Cornwall.HO', 'English_Cornwall.HO', 'English Cornwall'),
    ('English_Kent.HO', 'English_Kent.HO', 'English Kent'),
]


def unique_groups(fam, existing, requested=REQUESTED):
    identities = fam[1].str.replace(r'\.(HO|DG)$', '', regex=True)
    seen = set(identities[fam[0].isin(existing)])
    groups = []
    for pop, family, label in requested:
        candidates = fam.index[fam[0] == family]
        ids = []
        for i in candidates:
            if identities[i] not in seen:
                ids.append(int(i))
                seen.add(identities[i])
        if not ids:
            raise ValueError('No new unique individuals for ' + family)
        groups.append((pop, family, label, ids, dict(
            original_family_n=len(candidates), excluded_duplicate_n=len(candidates)-len(ids),
            normalized_ids_sha256=hashlib.sha256('\n'.join(sorted(identities[ids])).encode()).hexdigest())))
    return groups


def extend(prefix, requested=REQUESTED, version='1.4.2', metadata_key='european_extension', regions=None):
    prefix = Path(prefix)
    folder = ROOT / 'referencias'
    path = folder / 'painel_contagens.npz'
    catalog = json.loads((folder / 'populacoes.json').read_text())
    existing = {p['id'] for p in catalog}
    # Imported catalog IDs can differ from the source family names. Include
    # their original families so a later extension cannot reuse their people.
    represented = existing | {p['original_population'] for p in catalog if 'original_population' in p}
    if all(p in existing for p, _, _ in requested):
        return
    if any(p in existing for p, _, _ in requested):
        raise ValueError('Partially imported extension; restore the prior panel first')
    manifest = json.loads((folder / 'manifesto.json').read_text())
    if hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest() != manifest['bed_sha256']:
        raise ValueError('Original BED hash mismatch')
    with np.load(path, allow_pickle=False) as z:
        data = {k: z[k] for k in z.files}
    fam = pd.read_csv(prefix.with_suffix('.fam'), sep=r'\s+', header=None, dtype=str)
    bim = pd.read_csv(prefix.with_suffix('.bim'), sep=r'\s+', header=None,
                      names=['chr', 'rsid', 'map', 'pos', 'a1', 'a2'])
    rows = np.flatnonzero(bim.chr.between(1, 22))
    for field in ('rsid', 'chr', 'pos', 'a1', 'a2'):
        if not np.array_equal(bim[field].to_numpy()[rows], data[field]):
            raise ValueError('Original marker mismatch: ' + field)
    stride = (len(fam) + 3) // 4
    with prefix.with_suffix('.bed').open('rb') as f:
        if f.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Unexpected BED encoding')
    bed = np.memmap(prefix.with_suffix('.bed'), dtype=np.uint8, offset=3,
                    mode='r', shape=(len(bim), stride))
    audit = []
    for pop, family, label, ids, dedup in unique_groups(fam, represented, requested):
        ids = np.array(ids)
        bits = (bed[np.ix_(rows, ids // 4)] >> (2 * (ids % 4))) & 3
        ac = np.array([2, 0, 1, 0], dtype=np.uint16)[bits].sum(1, dtype=np.uint16)
        called = (bits != 1).sum(1, dtype=np.uint16)
        data['ac'] = np.column_stack([data['ac'], ac])
        data['called'] = np.column_stack([data['called'], called])
        data['populations'] = np.append(data['populations'], pop)
        catalog.append(dict(id=pop, label=label, region=(regions or {}).get(pop,'Europeu'), n=len(ids),
                            source='AADR v66 — original HO subset', original_population=family,
                            deduplication=dedup))
        audit.append(dict(id=pop, original_population=family, n=len(ids), **dedup))
    np.savez_compressed(path, **data)
    catalog.sort(key=lambda p: p['id'])
    (folder / 'populacoes.json').write_text(json.dumps(catalog, ensure_ascii=False, indent=2))
    pd.DataFrame(catalog).drop(columns=['deduplication'], errors='ignore').to_csv(folder / 'populacoes.csv', index=False)
    manifest.update(version=version, n_populations=len(catalog),
                    n_individuals=sum(p['n'] for p in catalog),
                    panel_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    manifest[metadata_key] = dict(source_bed_sha256=manifest['bed_sha256'],
        groups=audit, individuals_added=sum(g['n'] for g in audit),
        note='HO/DG suffixes normalized before excluding individuals already used anywhere in the original catalog. Only modern references selected; no modern Portuguese samples available.')
    manifest['notes'] = [n for n in manifest['notes'] if not n.startswith('Sem portugueses modernos')]
    manifest['notes'].append('Sem portugueses modernos, Açores, Madeira ou Romani próprios; Angola e Moçambique estão disponíveis em Semo 2019.')
    (folder / 'manifesto.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2))
    print(json.dumps(manifest[metadata_key], ensure_ascii=False, indent=2))


if __name__ == '__main__':
    extend(sys.argv[1])
