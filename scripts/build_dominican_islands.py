"""Rebuild the Dominican insular subset from the original HO prefix and Canary ZIP."""
from pathlib import Path
import base64
import hashlib
import io
import json
import sys
import zipfile
import zlib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import caribe as cb
from build_turquia_caucaso import EXPECTED,digest


def read_plink(get,z):
    fam=pd.read_csv(get('fam'),sep=r'\s+',header=None,dtype=str)
    bim=pd.read_csv(get('bim'),sep=r'\s+',header=None)
    stride=(len(fam)+3)//4
    with get('bed') as f:
        if f.read(3)!=b'\x6c\x1b\x01':
            raise ValueError('SNP-major PLINK required')
        bed=np.frombuffer(f.read(),np.uint8).reshape(len(bim),stride)
    markers={(str(rs),int(ch),int(pos)):i for i,(ch,rs,_,pos,a,b) in enumerate(bim.itertuples(index=False,name=None))
             if str(ch).isdigit() and 1<=int(ch)<=22}
    pairs=[(i,markers[k]) for i,k in enumerate(zip(z['rsid'],z['chr'],z['pos'])) if k in markers]
    ids,rows=np.asarray(pairs).T
    a,b=bim.iloc[rows,[4,5]].to_numpy().T
    x,y=z['a1'][ids],z['a2'][ids]
    flip=(a==y)&(b==x)
    if not np.all(flip|((a==x)&(b==y))):
        raise ValueError('Allele mismatch')
    return fam,bed,ids,rows,flip


def build(prefix,archive):
    folder=ROOT/'referencias'
    manifest=json.loads((folder/'manifesto.json').read_text())
    ext=next(e for e in manifest['external_sources'] if e['doi']=='10.1093/molbev/msy190')
    path=folder/'painel_contagens.npz'
    if digest(path)!=manifest['panel_sha256'] or digest(Path(archive))!=ext['archive_sha256']:
        raise ValueError('Original panel or Canary archive mismatch')
    files={k:Path(prefix).with_suffix('.'+k) for k in ('bed','fam','bim')}
    for k,p in files.items():
        if digest(p)!=(manifest['bed_sha256'] if k=='bed' else EXPECTED[k]):
            raise ValueError('HO input mismatch')
    with np.load(path,allow_pickle=False) as data:
        z={k:data[k] for k in data.files}
    index={name:i for i,name in enumerate(z['populations'])}
    columns=[]; entries=[]; seen=set()
    def select(plink,child,parent,n):
        fam,bed,ids,rows,flip=plink
        group=parent.removeprefix('Canary2018_')
        members=fam.index[fam[0]==group].to_numpy()
        bits=(bed[np.ix_(rows,members//4)]>>(2*(members%4)))&3
        called=(bits!=1)
        a1=np.array([2,0,1,0],dtype=np.uint8)[bits]
        a1[flip]=np.where(called[flip],2-a1[flip],0)
        def counts(mask):
            result=np.zeros((len(z['rsid']),2),dtype=np.int64)
            result[ids,0]=a1[:,mask].sum(1)
            result[ids,1]=called[:,mask].sum(1)
            return result
        # Verify all parent calls, including strand/order, before downsampling.
        full=counts(slice(None))
        for i,key in enumerate(('ac','called')):
            np.testing.assert_array_equal(full[:,i],z[key][:,index[parent]])
        identifiers=fam.loc[members,1].tolist()
        if len(identifiers)!=len(set(identifiers)) or len(identifiers)<n:
            raise ValueError('Invalid source group')
        def tie(i):
            return hashlib.sha256(('dominicano-15-v1:'+parent+':'+identifiers[i]).encode()).digest()
        observed=called.sum(0)
        sel=sorted(range(len(members)),key=lambda i:(-int(observed[i]),tie(i)))[:n]
        chosen={identifiers[i] for i in sel}
        if seen.intersection(chosen):
            raise ValueError('Repeated participant')
        seen.update(chosen)
        columns.append(counts(sel))
        label='Canárias — '+group.replace('_',' ') if parent.startswith('Canary2018_') else group.split('_')[1].split('.')[0]
        entries.append(dict(id=child,label=label,n=n,region='Europeu',ploidy=2,subset_of=parent,
            parent_n=len(members),parent_counts_verified=True,
            source=ext['doi'] if parent.startswith('Canary2018_') else manifest['doi'],
            selected_ids_sha256=hashlib.sha256('\n'.join(sorted(chosen)).encode()).hexdigest()))
    ho=read_plink(lambda k:files[k].open('rb'),z)
    for child in cb.DOM_BALEARIC:
        select(ho,child,*cb.INSULAR_SUBSETS[child])
    with zipfile.ZipFile(archive) as f:
        canary=read_plink(lambda k:io.BytesIO(f.read(next(s for s in f.namelist() if s.endswith('.'+k)))),z)
    for child in cb.DOM_CANARIES:
        select(canary,child,*cb.INSULAR_SUBSETS[child])
    if len(seen)!=15:
        raise ValueError('Expected 15 distinct participants')
    raw=np.column_stack(columns).astype(np.uint8).tobytes()
    doc=dict(parent_panel_sha256=manifest['panel_sha256'],source_bed_sha256=manifest['bed_sha256'],
        canary_archive_sha256=ext['archive_sha256'],marker_count=len(z['rsid']),cohorts=entries,
        selection='Most called panel positions per population, ties by SHA256(dominicano-15-v1:parent:ID)',
        data_sha256=hashlib.sha256(raw).hexdigest(),data_encoding='base64(zlib(uint8 A1 count, called people per group))',
        data=base64.b64encode(zlib.compress(raw,9)).decode('ascii'))
    (folder/'dominicano_insular.json').write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
    print([(e['label'],e['n']) for e in entries])


if __name__=='__main__':
    build(*sys.argv[1:])
