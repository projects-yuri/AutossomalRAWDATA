"""Build the aggregate extension from the original PLINK prefix and AADR janno.
Usage: python scripts/build_turquia_caucaso.py path/ho_merged_plink path/metadata.janno.txt
No target sample, personal identifier or individual call is exported.
"""
import base64
import hashlib
import json
from pathlib import Path
import sys
import zlib

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from turquia_caucaso import EXTENSION, regional_sources

FOLDER = ROOT/'referencias'
# Original FAM population, exact janno group, number after QC and display label.
SPEC = {
    'TC_Aydin': ('Turkish_Aydin','Turkish',7,'Aydın'),
    'TC_Balikesir': ('Turkish_Balikesir','Turkish',5,'Balıkesir'),
    'TC_Istanbul': ('Turkish_Istanbul','Turkish',10,'Istambul'),
    'Turkish_Kayseri.HO': ('Turkish_Kayseri','Turkish',10,'Kayseri'),
    'TC_Adana': ('Turkish_West','Turkish',7,'Adana'),
    'TC_Trabzon': ('Turkish_Trabzon','Turkish_Trabzon',9,'Trabzon'),
    'Armenian.HO': ('Armenian','Armenian',10,'Erevã · Shengavit'),
    'TC_Arzni': ('Assyrian_WGA','Assyrian',4,'Arzni · assírios'),
    'TC_Armavir': ('Ezid','Ezid',8,'Armavir e Aragatsotn · yazidis'),
    'TC_Megrelia': ('Megrelian','Georgian',10,'Zugdidi · Mingrélia'),
    'TC_Tbilisi': ('Georgian_WGA','Georgian_WGA',2,'Tbilisi'),
    'TC_Agjabedi': ('Azerbaijani_Republic_Agjabedi','Azeri',9,'Agjabedi'),
    'TC_Baku': ('Azeri_WGA','Azeri',3,'Baku'),
    'TC_Circassian': ('Circassian','Circassian',9,'Circassianos'),
    'TC_Ossetian': ('Ossetian','Ossetian',6,'Ossétia do Norte'),
    'TC_Ingush': ('Ingushian','Ingushian',10,'Inguchétia'),
    'TC_Avar': ('Avar','Avar',8,'Ávaros'),
    'TC_Dargin': ('Darginian','Darginian',8,'Darguines'),
    'TC_Tabasaran': ('Tabasaran','Tabasaran',10,'Tabassaranos'),
    'TC_Kurd': ('Kurd','Kurd',8,'Curdos da Adigueia'),
    'TC_CentralIran': ('Iranian_Central','Iranian_Non_Zoroastrian',5,'Irã Central'),
    'TC_Mazandaran': ('Iranian_Mazandarani','Iranian',10,'Mazandarão'),
    'Greek_Central_Macedonia.HO': ('Greek_Central_Macedonia','Greek',13,'Tessalônica'),
    'TC_Cyprus': ('Cypriot','Cypriot',5,'Nicósia'),
    'TC_Lebanon3': ('Lebanese','Lebanese',8,'Líbano · seleção de 3'),
}
EXPECTED = {
    'fam':'63435fc7d723423df31c6a60e9a7b6f9a4f57028041fb811769cf14dfa303451',
    'bim':'6330a538f0e95230c97654b009fce6c938335d0a612cae228e43a84c1cb539c4',
    'janno':'f7f88a791a8ab13e9c09b46276fca62eebbbb2b0e66f7f758376b59304649410',
}

def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def build(prefix, janno):
    manifest=json.loads((FOLDER/'manifesto.json').read_text())
    paths={k:Path(prefix).with_suffix('.'+k) for k in ('fam','bim','bed')}
    paths['janno']=Path(janno)
    paths['parent']=FOLDER/'painel_contagens.npz'
    for k,h in dict(EXPECTED,bed=manifest['bed_sha256'],parent=manifest['panel_sha256']).items():
        if digest(paths[k])!=h:
            raise ValueError('Unexpected input: '+k)
    fam=pd.read_csv(paths['fam'],sep=r'\s+',header=None,dtype=str)
    meta=pd.read_csv(janno,sep='\t',dtype=str,keep_default_na=False)
    x=fam.join(meta.set_index('AADR_Genetic_ID'),on=1,validate='many_to_one')
    bim=pd.read_csv(paths['bim'],sep=r'\s+',header=None)
    idx=np.flatnonzero(bim[0].between(1,22))
    with np.load(paths['parent'],allow_pickle=False) as z:
        panel={k:z[k] for k in z.files}
    for col,key in enumerate(('chr','rsid','map_morgans','pos','a1','a2')):
        np.testing.assert_array_equal(bim.iloc[idx,col].to_numpy(),panel[key])
    stride=(len(fam)+3)//4
    with paths['bed'].open('rb') as f:
        if f.read(3)!=b'\x6c\x1b\x01':
            raise ValueError('Expected SNP-major PLINK')
    bed=np.memmap(paths['bed'],dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
    sections={p:section for _,pops,section in regional_sources(lambda *a:a) for p in pops}
    if set(sections)!=set(SPEC):
        raise ValueError('Source list differs from recipe')
    entries,columns,seen,original=[],[],set(),[]
    for key,(parent,group,n,label) in SPEC.items():
        pop=parent+'.HO'
        rows=x[(x[0]==pop)&(x.Group_Name==group)&(x.AADR_Date_Mean_BP=='0')&
               (x.AADR_Assessment=='Pass')&(x.Genotype_Ploidy=='diploid')&
               (x.AADR_Family_Relations=='..')]
        if key=='TC_Adana':
            rows=rows[rows.AADR_Locality=='Adana']
        if len(rows)!=n:
            raise ValueError(f'{key}: expected {n}, found {len(rows)}')
        if key=='TC_Lebanon3':
            # Uniform, reproducible selection independent of genotype and target.
            rows=rows.sample(n=3,random_state=1420)
        ids=set(rows.AADR_Individual_ID)
        if len(ids)!=len(rows) or ids & seen or '..' in ids:
            raise ValueError('Duplicate or unknown individual: '+key)
        seen.update(ids)
        j=rows.index.to_numpy()
        bits=(bed[np.ix_(idx,j//4)]>>(2*(j%4)))&3
        ac=np.array([2,0,1,0],dtype=np.uint8)[bits].sum(1,dtype=np.uint8)
        called=(bits!=1).sum(1,dtype=np.uint8)
        entry=dict(id=key,label=label,n=len(j),region=sections[key],source=pop,
                   janno_group=group,localities=sorted(rows.AADR_Locality.unique()),ploidy=2)
        if key not in EXTENSION:
            i=list(panel['populations']).index(key)
            np.testing.assert_array_equal(panel['ac'][:,i],ac)
            np.testing.assert_array_equal(panel['called'][:,i],called)
            original.append(entry)
            continue
        if pop in panel['populations']:
            entry['subset_of']=pop
        if key=='TC_Lebanon3':
            entry.update(selection_seed="1420",selection_method='pandas.sample without replacement')
        entries.append(entry)
        columns.extend((ac,called))
    raw=np.column_stack(columns).tobytes()
    result=dict(parent_panel_sha256=manifest['panel_sha256'],source_bed_sha256=manifest['bed_sha256'],
        source_hashes=EXPECTED,doi=manifest['doi'],marker_count=len(idx),individual_count=len(seen),
        selection='AADR v66 HO / BP=0, Pass, diploid, no listed family relation, exact group and FAM match',
        cohorts=entries,verified_existing=original,data_sha256=hashlib.sha256(raw).hexdigest(),
        data=base64.b64encode(zlib.compress(raw,9)).decode('ascii'))
    (FOLDER/'turquia_caucaso_counts.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(len(seen),'individuals,',len(entries),'additional cohorts')
if __name__=='__main__':
    build(*sys.argv[1:])
