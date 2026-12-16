"""Import the 22 modern German references in GEO GSE73996, never British.

Reproduction (optional import-time dependency: pyliftover==0.4.1):
  python scripts/extend_german_references.py /path/SIBERIA /path/hg18ToHg19.over.chain.gz

Sources: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73996/suppl/
https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg19.over.chain.gz
Only aggregated counts enter the app; original genotypes stay outside the repo.
"""
from pathlib import Path
import hashlib
import json
import sys
import tempfile

import numpy as np
import pandas as pd
from import_plink_reference import append_groups, ROOT

HASHES = {
    'bed': '4895f6134de59578383d13c7762ce2a02ae399152fea9c1cc342ca85e3d4ec24',
    'bim': 'e102f9b2377f1329b48551698319e7e8dd3f889c274d336afe60ce056953ee17',
    'fam': '6ec3cf046d23f11a16b1d27b64782be27612f0f8fad1863ab6a6024588c79034',
}
CHAIN_SHA256 = 'f1e57673d8f306ea4ed1553ea5fc2001b3cc3d149eef501fc97305b3b3e2a9d6'
# The series pairs German01..German33 with these IDs (GSM1907638..GSM1907659).
GERMAN_IDS = ['GRC100440' + str(i) for i in
              (44,45,46,47,48,49,50,51,52,53,54,55,57,58,59,60,61,63,64,65,66,67)]


def harmonize_rows(rows, convert):
    """PLINK positions are 1-based; chain positions are 0-based.

    Unmapped/ambiguous/non-autosomal loci are disabled, never imputed.
    Complement both alleles when a locus changes orientation.
    """
    complement = str.maketrans('ACGT', 'TGCA')
    for ch, rs, cm, pos, a1, a2 in rows:
        mapped = convert('chr' + ch, int(pos) - 1) if ch.isdigit() and 1 <= int(ch) <= 22 and int(pos) > 0 else []
        if len(mapped or []) == 1:
            chrom, base, strand, score = mapped[0]
            chrom = chrom.removeprefix('chr')
            if chrom.isdigit() and 1 <= int(chrom) <= 22:
                if strand == '-':
                    a1, a2 = a1.translate(complement), a2.translate(complement)
                yield chrom, rs, cm, str(base + 1), a1, a2
                continue
        yield '0', rs, cm, '0', a1, a2


def extend(prefix, chain):
    from pyliftover import LiftOver
    prefix, chain = Path(prefix).resolve(), Path(chain).resolve()
    for ext, expected in HASHES.items():
        if hashlib.sha256(prefix.with_suffix('.' + ext).read_bytes()).hexdigest() != expected:
            raise ValueError('Unexpected GSE73996 source: ' + ext)
    if hashlib.sha256(chain.read_bytes()).hexdigest() != CHAIN_SHA256:
        raise ValueError('Unexpected hg18-to-hg19 chain')
    fam = pd.read_csv(prefix.with_suffix('.fam'), sep=r'\s+', header=None, dtype=str)
    if set(GERMAN_IDS) - set(fam[1]) or fam[1].duplicated().any():
        raise ValueError('German source IDs are missing or duplicated')
    lifter = LiftOver(str(chain))
    bim = pd.read_csv(prefix.with_suffix('.bim'), sep=r'\s+', header=None, dtype=str)
    with np.load(ROOT / 'referencias' / 'painel_contagens.npz') as data:
        target = {rs: (str(ch), str(pos)) for rs, ch, pos in zip(data['rsid'], data['chr'], data['pos'])}
    overlap = int(bim[1].isin(target).sum())
    with tempfile.TemporaryDirectory() as temp:
        lifted = Path(temp) / 'reference_b37'
        lifted.with_suffix('.bed').symlink_to(prefix.with_suffix('.bed'))
        lifted.with_suffix('.fam').symlink_to(prefix.with_suffix('.fam'))
        matched = 0
        with lifted.with_suffix('.bim').open('w') as stream:
            for row in harmonize_rows(bim.itertuples(index=False, name=None), lifter.convert_coordinate):
                matched += target.get(row[1]) == (row[0], row[3])
                stream.write('\t'.join(row) + '\n')
        if overlap < 5000 or matched / overlap < .95:
            raise ValueError('Assembly conversion does not agree with reference SNP coordinates')
        source = dict(
            doi='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73996',
            name='GSE73996 modern German references',
            source_url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73996/suppl/',
            source_sha256=HASHES, build_conversion='hg18 to hg19; unique chain mapping + exact rsID/chr/position agreement',
            chain_sha256=CHAIN_SHA256, overlap_rsids=overlap, lifted_coordinate_matches=matched,
            sample_metadata='German01..German33; 22 samples GSM1907638..GSM1907659',
            note='Only German references selected. Missing loci remain uncalled; ambiguous allele pairs are excluded.')
        append_groups(lifted, [dict(id='German_GSE73996', label='German', region='Europeu',
                                   individuals=GERMAN_IDS)], source)
    path = ROOT / 'referencias' / 'manifesto.json'
    manifest = json.loads(path.read_text())
    manifest['version'] = '1.7.0'
    manifest['missing_requested_populations'] = [p for p in manifest['missing_requested_populations'] if p != 'German']
    path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    extend(sys.argv[1], sys.argv[2])
