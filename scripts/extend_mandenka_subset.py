"""Append a fixed eight-person subset; original HO counts are verified first.

Public reference IDs are ordered by SHA-256(seed + colon + normalized ID),
independently of genotypes, estimated ancestry or private RAWs. The subset and
Mandenka.HO overlap and are forbidden together in a model. No missing calls
are filled, and the original 17-person cohort is retained unchanged.
"""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
POPULATION='Mandenka_Controlled8.HO'
PARENT='Mandenka.HO'
SEED='senegambia-reference-v1'

def select_ids(ids):
 if len(ids)!=len(set(ids)) or len(ids)<8:raise ValueError('Distinct reference IDs required')
 return sorted(ids,key=lambda x:hashlib.sha256((SEED+':'+x.removesuffix('.HO')).encode()).hexdigest())[:8]

def extend(prefix):
 prefix=Path(prefix);folder=ROOT/'referencias';path=folder/'painel_contagens.npz'
 manifest=json.loads((folder/'manifesto.json').read_text())
 if hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()!=manifest['bed_sha256']:raise ValueError('Original BED checksum mismatch')
 with np.load(path,allow_pickle=False) as z:data={k:z[k] for k in z.files}
 if POPULATION in data['populations']:raise ValueError('Subset already imported')
 fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
 bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,names=['chr','rsid','map','pos','a1','a2'])
 rows=np.flatnonzero(bim.chr.between(1,22))
 for field in ['rsid','chr','pos','a1','a2']:
  if not np.array_equal(bim[field].to_numpy()[rows],data[field]):raise ValueError('Original marker mismatch: '+field)
 eligible=fam.index[fam[0]==PARENT].to_numpy()
 if len(eligible)!=17 or fam[1].duplicated().any():raise ValueError('Unexpected reference IDs')
 selected=select_ids(fam.loc[eligible,1].tolist());ids=fam.index[fam[1].isin(selected)].to_numpy()
 stride=(len(fam)+3)//4
 if prefix.with_suffix('.bed').stat().st_size!=3+len(bim)*stride:raise ValueError('Invalid BED dimensions')
 with prefix.with_suffix('.bed').open('rb') as f:
  if f.read(3)!=b'\x6c\x1b\x01':raise ValueError('Unexpected BED format')
 bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
 def counts(indices):
  bits=(bed[np.ix_(rows,indices//4)]>>(2*(indices%4)))&3
  return np.array([2,0,1,0],dtype=np.uint16)[bits].sum(1,dtype=np.uint16),(bits!=1).sum(1,dtype=np.uint16)
 ac,called=counts(eligible);parent=list(data['populations']).index(PARENT)
 if not np.array_equal(ac,data['ac'][:,parent]) or not np.array_equal(called,data['called'][:,parent]):raise ValueError('Parent aggregate differs from source')
 ac,called=counts(ids)
 data['ac']=np.column_stack([data['ac'],ac]);data['called']=np.column_stack([data['called'],called]);data['populations']=np.append(data['populations'],POPULATION)
 catalog=json.loads((folder/'populacoes.json').read_text())
 catalog.append(dict(id=POPULATION,label='Mandenka — subamostra fixa (8)',region='Subsaariano',n=8,
  source='AADR v66 — original HO subset',subset_of=PARENT,selection_seed=SEED,
  selection_method='first eight SHA-256(seed + colon + normalized public reference ID)',
  selected_ids_sha256=hashlib.sha256('\n'.join(sorted(selected)).encode()).hexdigest()))
 catalog.sort(key=lambda p:p['id']);np.savez_compressed(path,**data)
 (folder/'populacoes.json').write_text(json.dumps(catalog,ensure_ascii=False,indent=2));pd.DataFrame(catalog).to_csv(folder/'populacoes.csv',index=False)
 manifest.update(version='1.24.0',n_populations=len(catalog),n_individuals=sum(p['n'] for p in catalog),panel_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
 manifest['mandenka_subset']=dict(id=POPULATION,subset_of=PARENT,n=8,seed=SEED,source_bed_sha256=manifest['bed_sha256'],parent_counts_verified=True,
  note='Alternative view of eight existing participants, not eight new independent participants. Never combine with parent; no ancestry-based selection or imputation.')
 (folder/'manifesto.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))

if __name__=='__main__':extend(sys.argv[1])
