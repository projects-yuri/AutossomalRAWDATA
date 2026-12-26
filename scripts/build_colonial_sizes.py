"""Append four verified aggregate subsets to build_sample_sizes.py output.

Usage: python scripts/build_colonial_sizes.py plinkformat.gzip GEO_SOFT_DIR
Reference coverage and stable identifiers determine selection, independently of users.
"""
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tarfile
from tempfile import TemporaryDirectory
import zlib
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ancestralidade import Panel
from scripts.audit_bantu_references import verify_original_counts
from scripts.import_bulgarian_sephardic import ACCESSIONS, POPULATION, sample_calls

SUBSETS = {'Semo2019_Umbundu': 3, 'Semo2019_Nyaneka': 3, 'Semo2019_Ganguela': 3,
           POPULATION: 2}


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def build(archive, geo_dir):
    folder = ROOT/'referencias'
    panel = Panel(folder, load_subsets=False)
    manifest = panel.manifest
    semo = next(s for s in manifest['external_sources'] if s.get('accession') == 'E-MTAB-8450')
    if digest(archive) != semo['archive_sha256']:
        raise ValueError('Unexpected PLINK archive')
    blocks = {}

    def collect(code, names, indices, dosage, called):
        if code not in SUBSETS:
            return
        n = SUBSETS[code]
        if (len(names) != len(set(names)) or len(names) != panel.catalog_by_id[code]['n']
                or not 2 <= n <= len(names)-2 or code in blocks):
            raise ValueError('Invalid parent population: '+code)

        def counts(which):
            out = np.zeros((2, len(panel.z['chr'])), dtype=np.uint8)
            out[0, indices] = dosage[:, which].sum(1)
            out[1, indices] = called[:, which].sum(1)
            return out

        full = counts(slice(None))
        for j, key in enumerate(('ac', 'called')):
            np.testing.assert_array_equal(full[j], panel.z[key][:, panel.index[code]])
        support = called.sum(0)
        order = sorted(range(len(names)), key=lambda i: (
            -int(support[i]), hashlib.sha256(f'sizes-v1:{code}:{names[i]}'.encode()).digest()))
        chosen = order[:n]
        identity = hashlib.sha256('\n'.join(sorted(names[i] for i in chosen)).encode()).hexdigest()
        blocks[code] = zlib.compress(counts(chosen).tobytes(), 9), identity

    with TemporaryDirectory() as tmp:
        prefix = Path(tmp)/'semo'
        with tarfile.open(archive, 'r|gz') as tar:
            for member in tar:
                ext = Path(member.name).suffix.lower()
                if member.isfile() and ext in ('.bed', '.bim', '.fam'):
                    with tar.extractfile(member) as src, prefix.with_suffix(ext).open('xb') as dest:
                        shutil.copyfileobj(src, dest)
        audit = verify_original_counts(panel, prefix, on_verified=collect)
        if audit['compatible_snps'] != semo['qc']['compatible']:
            raise ValueError('Unexpected SNP count')

    # Match only the previously harmonized loci and reproduce both parent columns.
    indices = np.flatnonzero(panel.z['called'][:, panel.index[POPULATION]])
    target = {panel.z['rsid'][i]: i for i in indices}
    alleles = list(zip(panel.z['a1'], panel.z['a2']))
    calls = []
    for acc, expected in ACCESSIONS.items():
        path = geo_dir/(acc+'.soft')
        if digest(path) != expected:
            raise ValueError('Unexpected GEO file: '+acc)
        calls.append(sample_calls(path, acc, target, alleles)[indices])
    matrix = np.stack(calls, axis=1)
    collect(POPULATION, list(ACCESSIONS), indices, np.maximum(matrix, 0), matrix >= 0)

    index = folder/'sample_sizes.json'
    doc = json.loads(index.read_text())
    if doc['parent_panel_sha256'] != manifest['panel_sha256']:
        raise ValueError('Unexpected base panel')
    if doc['chunks'][-1].get('study') == 'E-MTAB-8450 + GSE21478':
        doc['chunks'].pop()
        doc['variants'] = [r for r in doc['variants'] if r['chunk'] < len(doc['chunks'])]
    if set(blocks) != set(SUBSETS) or any(r['population'] in SUBSETS for r in doc['variants']):
        raise ValueError('Missing or duplicate subset')
    chunk = len(doc['chunks'])
    path = folder/('sizes_%02d.bin' % chunk)
    data = bytearray()
    for code, n in SUBSETS.items():
        packed, identity = blocks[code]
        doc['variants'].append(dict(population=code, n=n, chunk=chunk, start=len(data),
                                    length=len(packed), selected_ids_sha256=identity))
        data.extend(packed)
    doc['inputs']['E-MTAB-8450'] = semo['archive_sha256']
    doc['inputs']['GSE21478'] = ACCESSIONS
    doc['chunks'].append(dict(path=path.name, sha256=hashlib.sha256(data).hexdigest(),
                              study='E-MTAB-8450 + GSE21478'))
    path.write_bytes(data)
    index.write_text(json.dumps(doc, indent=1)+'\n')
    print(path.name, len(data), SUBSETS)


if __name__ == '__main__':
    build(Path(sys.argv[1]), Path(sys.argv[2]))
