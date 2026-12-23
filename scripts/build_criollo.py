"""Rebuild the Criollo counts from the same two pinned PLINK inputs as Dominicano."""
import base64
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile
import zlib
import numpy as np
from build_dominican_islands import ROOT, digest, EXPECTED, read_plink
from import_cone_sul import SEED
import caribe as cb


def fingerprint(values):
    return hashlib.sha256('\n'.join(sorted(values)).encode()).hexdigest()


def build(prefix,archive):
    folder=ROOT/'referencias'
    manifest=json.loads((folder/'manifesto.json').read_text())
    ext=next(e for e in manifest['external_sources'] if e['doi']=='10.1093/molbev/msy190')
    path=folder/'painel_contagens.npz'
    files={k:Path(prefix).with_suffix('.'+k) for k in ('bed','fam','bim')}
    if digest(path)!=manifest['panel_sha256'] or digest(Path(archive))!=ext['archive_sha256']:
        raise ValueError('Unexpected panel or Canary archive')
    for k,p in files.items():
        if digest(p)!=(manifest['bed_sha256'] if k=='bed' else EXPECTED[k]):
            raise ValueError('Unexpected HO source')
    with np.load(path,allow_pickle=False) as f:
        z={k:f[k] for k in f.files}
    parents={}
    for name in ('cone_sul_counts','dominicano_insular'):
        parents.update({e['id']:e for e in json.loads((folder/(name+'.json')).read_text())['cohorts']})
    out=[];cols=[];seen=set()
    def add(plink,child,parent,size,canary):
        entry=parents[parent]
        fam,bed,ids,rows,flip=plink
        original=entry['subset_of']
        members=fam.index[fam[0]==original.removeprefix('Canary2018_')].to_numpy()
        names=fam.loc[members,1].tolist()
        bits=(bed[np.ix_(rows,members//4)]>>(2*(members%4)))&3
        called=(bits!=1)
        seed='dominicano-15-v1' if canary else SEED
        def key(i):
            h=hashlib.sha256((seed+':'+original+':'+names[i]).encode()).digest()
            return (-int(called[:,i].sum()) if canary else 0,h)
        order=sorted(range(len(names)),key=key)
        if fingerprint(names[i] for i in order[:entry['n']])!=entry['selected_ids_sha256']:
            raise ValueError('Parent selection mismatch for '+parent)
        selected=order[:size]
        chosen={names[i] for i in selected}
        if len(chosen)!=size or seen & chosen or size>=entry['n']:
            raise ValueError('Invalid selection')
        seen.update(chosen)
        ac=np.array([2,0,1,0],dtype=np.uint8)[bits[:,selected]]
        ac[flip]=np.where(called[:,selected][flip],2-ac[flip],0)
        col=np.zeros((len(z['rsid']),2),dtype=np.uint8)
        col[ids,0]=ac.sum(1)
        col[ids,1]=called[:,selected].sum(1)
        cols.append(col)
        out.append(dict(id=child,label=entry['label'],region=entry['region'],n=size,
            ploidy=2,subset_of=parent,source=entry['source'],selected_ids_sha256=fingerprint(chosen)))
    ho=read_plink(lambda k:files[k].open('rb'),z)
    for parent,child in cb.CRI_AFRICA.items():
        add(ho,child,parent,2,False)
    with zipfile.ZipFile(archive) as f:
        canary=read_plink(lambda k:io.BytesIO(f.read(next(s for s in f.namelist() if s.endswith('.'+k)))),z)
    for parent,child in zip(cb.DOM_CANARIES,cb.CRI_CANARIES):
        if child!=parent:
            add(canary,child,parent,1,True)
    raw=np.column_stack(cols).tobytes()
    doc=dict(parent_panel_sha256=manifest['panel_sha256'],source_bed_sha256=manifest['bed_sha256'],
        canary_archive_sha256=ext['archive_sha256'],marker_count=len(z['rsid']),cohorts=out,
        selection='First participant(s) in the original deterministic order of each verified parent cohort.',
        data_sha256=hashlib.sha256(raw).hexdigest(),data_encoding='base64(zlib(uint8 A1 count, called people per group))',
        data=base64.b64encode(zlib.compress(raw,9)).decode('ascii'))
    (folder/'criollo_counts.json').write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
    print([(e['label'],e['n']) for e in out])


if __name__=='__main__':
    build(*sys.argv[1:])
