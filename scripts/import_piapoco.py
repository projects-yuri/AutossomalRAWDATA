"""Aggregate additional Piapoco genotypes from the same public AADR v66 subset."""
import base64
import csv
import hashlib
import json
from pathlib import Path
import sys
import zlib

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(prefix, janno):
    folder = Path(__file__).resolve().parents[1] / 'referencias'
    prefix, janno = Path(prefix), Path(janno)
    manifest = json.loads((folder/'manifesto.json').read_text())
    matrix = folder/'painel_contagens.npz'
    bed, bim, fam = [prefix.with_suffix(ext) for ext in ('.bed','.bim','.fam')]
    expected = {matrix:manifest['panel_sha256'], bed:manifest['bed_sha256'],
        bim:'6330a538f0e95230c97654b009fce6c938335d0a612cae228e43a84c1cb539c4',
        fam:'63435fc7d723423df31c6a60e9a7b6f9a4f57028041fb811769cf14dfa303451',
        janno:'f7f88a791a8ab13e9c09b46276fca62eebbbb2b0e66f7f758376b59304649410'}
    if any(digest(p)!=sha for p,sha in expected.items()):
        raise ValueError('Input differs from the pinned AADR HO panel')
    samples = [line.split()[:2] for line in fam.read_text().splitlines()]
    with janno.open(encoding='utf8') as fh:
        meta = {r['Poseidon_ID']:r for r in csv.DictReader(fh,delimiter='\t')}
    original = [i for i,(group,_) in enumerate(samples) if group=='Piapoco.HO']
    seen = {meta[samples[i][1]]['AADR_Individual_ID'] for i in original}
    added = []
    for i,(group,key) in enumerate(samples):
        if group!='Piapoco.DG':
            continue
        r=meta[key]
        person=r['AADR_Individual_ID']
        if (person in seen or person in ('','..') or r['Group_Name']!='Piapoco'
            or r['Date_Type']!='modern' or r['Genotype_Ploidy']!='diploid'
            or r['AADR_Political_Entity']!='Colombia'
            or r['AADR_Assessment'].upper() not in ('PASS','PROVISIONAL_PASS')):
            continue
        seen.add(person)
        added.append(i)
    if (len(original),len(added),len(seen))!=(4,2,6):
        raise ValueError('Unexpected cohort sizes')
    loci = [line.split() for line in bim.read_text().splitlines()]
    rows = np.array([i for i,row in enumerate(loci) if 1<=int(row[0])<=22])
    data = np.memmap(bed,dtype='u1',mode='r',offset=3,shape=(len(loci),(len(samples)+3)//4))
    def counts(indices):
        idx=np.array(indices)
        gt=(data[np.ix_(rows,idx//4)]>>(2*(idx%4)))&3
        return np.column_stack([np.array([2,0,1,0])[gt].sum(1),(gt!=1).sum(1)])
    with np.load(matrix,allow_pickle=False) as z:
        for field,offset in [('rsid',1),('chr',0),('pos',3),('a1',4),('a2',5)]:
            if not np.array_equal(z[field].astype(str),[loci[i][offset] for i in rows]):
                raise ValueError('Panel alignment mismatch')
        col=list(z['populations']).index('Piapoco.HO')
        if not np.array_equal(counts(original),np.column_stack([z['ac'][:,col],z['called'][:,col]])):
            raise ValueError('Existing cohort does not match')
    extra=counts(added)
    raw=extra.astype('u1').tobytes()
    doc=dict(parent_panel_sha256=expected[matrix],source_bed_sha256=expected[bed],
        source_janno_sha256=expected[janno],marker_count=len(rows),
        cohorts=[dict(id='Piapoco_Additional.DG',label='Piapoco — Colômbia (adicionais)',
            region='Indígena americano',n=len(added),source='AADR v66 HO, Piapoco.DG, Colombia',
            selection_method='Modern diploid PASS or PROVISIONAL_PASS, distinct AADR_Individual_ID excluding Piapoco.HO')],
        data_sha256=hashlib.sha256(raw).hexdigest(),
        data_encoding='base64(zlib(uint8 row-major A1 dosage, called persons))',
        data=base64.b64encode(zlib.compress(raw,9)).decode())
    (folder/'piapoco_counts.json').write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
    print(len(added),'additional references,',int((extra[:,1]==2).sum()),'fully called SNPs')


if __name__=='__main__':
    build(*sys.argv[1:])
