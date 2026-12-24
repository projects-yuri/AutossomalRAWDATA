"""Recreate selectable aggregate sizes from the pinned HO and Canary inputs.

Usage: python scripts/build_sample_sizes.py HO_PREFIX HO.janno.txt Canary.zip
No personal raw file, fit, or estimated ancestry is used in selection.
"""
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile
import zlib
import numpy as np
import pandas as pd
from build_dominican_islands import ROOT, EXPECTED, digest, read_plink
from build_turquia_caucaso import SPEC
from import_cone_sul import MODERN, SEED
from ancestralidade import Panel
import caribe as cb


def build(prefix, janno, archive):
    folder=ROOT/'referencias'
    panel=Panel(folder,load_subsets=False)
    manifest=panel.manifest
    canary=next(e for e in manifest['external_sources'] if e['doi']=='10.1093/molbev/msy190')
    paths={k:Path(prefix).with_suffix('.'+k) for k in ('bed','bim','fam')}
    paths.update(janno=Path(janno),canary=Path(archive))
    for k,h in dict(EXPECTED,bed=manifest['bed_sha256'],canary=canary['archive_sha256']).items():
        if digest(paths[k])!=h:
            raise ValueError('Unexpected input: '+k)
    ho=read_plink(lambda k:paths[k].open('rb'),panel.z)
    meta=pd.read_csv(janno,sep='\t',dtype=str,keep_default_na=False)
    x=ho[0].join(meta.set_index('AADR_Genetic_ID'),on=1,validate='many_to_one')
    with zipfile.ZipFile(archive) as z:
        islands=read_plink(lambda k:io.BytesIO(z.read(next(s for s in z.namelist() if s.endswith('.'+k)))),panel.z)
    norm=x[1].str.replace(r'\.(HO|DG)$','',regex=True)
    wanted={k for recipe in panel.models.values() for s in recipe for k in s['populations']}
    wanted.update((*cb.CANARIES,'Italian_Emilia.HO','Italian_Calabria.HO','Italian_Piedmont.HO',
                   'Sicilian.HO','Italian_North.HO','Italian_Veneto.HO','Mandenka.HO'))
    modern={k:(par,n) for k,par,n,_ in MODERN}
    # Aggregate blocks of >=2 people, with no singleton step or remainder.
    # Each larger choice includes all members of the previous smaller one.
    variants=[]
    buf=bytearray()
    chunks=[]
    def flush():
        if not buf:return
        path='sizes_%02d.bin'%len(chunks)
        (folder/path).write_bytes(buf)
        chunks.append(dict(path=path,sha256=hashlib.sha256(buf).hexdigest()))
        buf.clear()
    for code in sorted(wanted):
        entry=panel.catalog_by_id[code]
        n=entry['n']
        if n<4 or entry.get('ploidy')==1:continue
        is_canary=code in cb.CANARIES
        fam,bed,ids,rows,flip=islands if is_canary else ho
        group=entry.get('original_population',code).removeprefix('Canary2018_')
        members=fam.index[fam[0]==group].tolist()
        if code in SPEC:
            parent,grp,_,_=SPEC[code]
            sel=x[(x[0]==parent+'.HO')&(x.Group_Name==grp)&(x.AADR_Date_Mean_BP=='0')&
                  (x.AADR_Assessment=='Pass')&(x.Genotype_Ploidy=='diploid')&(x.AADR_Family_Relations=='..')]
            if code=='TC_Adana':sel=sel[sel.AADR_Locality=='Adana']
            members=sel.index.tolist()
        elif code in modern:
            parent,qty=modern[code]
            members=sorted(fam.index[fam[0]==parent],
                key=lambda i:hashlib.sha256((SEED+':'+parent+':'+fam.loc[i,1]).encode()).digest())[:qty]
        elif code.startswith('IberiaV66_') and group.endswith('.DG'):
            seen=set(norm[fam[0]==group[:-3]+'.HO'])
            members=[i for i in members if norm[i] not in seen]
        if not members:
            print('Aggregate only:',code)
            continue
        if n!=len(members):
            raise ValueError((code,len(members),n))
        members=np.asarray(members)
        bits=(bed[np.ix_(rows,members//4)]>>(2*(members%4)))&3
        called=bits!=1
        ac=np.array([2,0,1,0],dtype=np.uint8)[bits]
        ac[flip]=np.where(called[flip],2-ac[flip],0)
        def counts(subset):
            out=np.zeros((2,len(panel.z['chr'])),dtype=np.uint8)
            out[0,ids]=ac[:,subset].sum(1)
            out[1,ids]=called[:,subset].sum(1)
            return out
        full=counts(slice(None))
        for j,k in enumerate(('ac','called')):
            if not np.array_equal(full[j],panel.z[k][:,panel.index[code]]):
                raise ValueError('Parent mismatch: '+code)
        names=fam.loc[members,1].tolist()
        if len(set(names))!=n:raise ValueError('Duplicate in '+code)
        totals=called.sum(0)
        def key(i):
            return (-int(totals[i]),hashlib.sha256(('sizes-v1:'+code+':'+names[i]).encode()).digest())
        order=sorted(range(n),key=key)
        for size in (2,4,6,8,12,16):
            if size>n-2 or (is_canary and size>8):break
            selected=order[:size]
            packed=zlib.compress(counts(selected).tobytes(),9)
            if len(buf)+len(packed)>410000:flush()
            variants.append(dict(population=code,n=size,chunk=len(chunks),start=len(buf),length=len(packed),
                selected_ids_sha256=hashlib.sha256('\n'.join(sorted(names[i] for i in selected)).encode()).hexdigest()))
            buf.extend(packed)
    flush()
    doc=dict(parent_panel_sha256=manifest['panel_sha256'],inputs={k:digest(v) for k,v in paths.items()},
             selection='Descending observed calls on panel, then SHA256(sizes-v1:population:ID)',
             encoding='zlib, uint8 A1 then uint8 called',chunks=chunks,variants=variants)
    (folder/'sample_sizes.json').write_text(json.dumps(doc,indent=1)+'\n')
    print(len(set(v['population'] for v in variants)),len(variants),len(chunks))

if __name__=='__main__':
    build(*sys.argv[1:])
