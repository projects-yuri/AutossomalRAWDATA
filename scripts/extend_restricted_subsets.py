"""Recount fixed public subsets for model 5; never accepts individual RAW targets.

Selection uses a published seed and IDs only, without ancestry or fit scores.
All complete parent counts and marker coordinates are verified before writing.
"""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
SEED='restricted-immigrant-references-v1'
SUBSETS=[('Czech_Restricted2.HO','Czech.HO','Czech.HO',2,'Tchecos — subamostra fixa (2)'),
 ('Italian_Lombardy_Fixed2.HO','Italian_Lombardy.HO','Italian_Lombardy.HO',2,'Lombardia — subamostra fixa (2)'),
 ('Italian_Campania_Fixed2.HO','Italian_Campania.HO','Italian_Campania.HO',2,'Campânia — subamostra fixa (2)'),
 ('Ukrainian_Lviv_Restricted1.HO','Ukrainian_Lviv.HO','Ukrainian_Lviv.HO',1,'Ucranianos de Lviv — subamostra fixa (1)'),
 ('Jew_Ashkenazi_Restricted4.HO','Jew_Ashkenazi.HO','Jew_Ashkenazi.HO',4,'Ashkenazi — subamostra fixa experimental (4)'),
 ('Jew_Ashkenazi_Restricted1.HO','Jew_Ashkenazi.HO','Jew_Ashkenazi.HO',1,'Ashkenazi — subamostra fixa experimental (1)')]

def select_ids(ids,parent,n):
 if len(ids)!=len(set(ids)) or len(ids)<n:raise ValueError('Distinct reference IDs required')
 return sorted(ids,key=lambda x:hashlib.sha256((SEED+':'+parent+':'+x.removesuffix('.HO').removesuffix('.DG')).encode()).hexdigest())[:n]

def extend(prefix):
 prefix=Path(prefix);folder=ROOT/'referencias';path=folder/'painel_contagens.npz'
 manifest=json.loads((folder/'manifesto.json').read_text());before=hashlib.sha256(path.read_bytes()).hexdigest()
 if before!=manifest['panel_sha256']:raise ValueError('Panel checksum mismatch')
 if hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()!=manifest['bed_sha256']:raise ValueError('Original BED checksum mismatch')
 with np.load(path,allow_pickle=False) as z:data={k:z[k] for k in z.files}
 catalog=json.loads((folder/'populacoes.json').read_text())
 pending=[row for row in SUBSETS if row[0] not in data['populations']]
 if not pending:raise ValueError('Subsets already imported')
 fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
 bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,names=['chr','rsid','map','pos','a1','a2'])
 rows=np.flatnonzero(bim.chr.between(1,22));stride=(len(fam)+3)//4
 for field in ['rsid','chr','pos','a1','a2']:
  if not np.array_equal(bim[field].to_numpy()[rows],data[field]):raise ValueError('Original marker mismatch: '+field)
 if fam[1].duplicated().any():raise ValueError('Duplicate public IDs')
 if prefix.with_suffix('.bed').stat().st_size!=3+len(bim)*stride:raise ValueError('Invalid BED dimensions')
 with prefix.with_suffix('.bed').open('rb') as f:
  if f.read(3)!=b'\x6c\x1b\x01':raise ValueError('Unexpected BED format')
 bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
 def counts(indices):
  bits=(bed[np.ix_(rows,indices//4)]>>(2*(indices%4)))&3
  return np.array([2,0,1,0],dtype=np.uint16)[bits].sum(1,dtype=np.uint16),(bits!=1).sum(1,dtype=np.uint16)
 previous=manifest.get('restricted_subsets',{})
 audits=previous.get('cohorts',[]).copy()
 for pop,parent,family,n,label in pending:
  eligible=fam.index[fam[0]==family].to_numpy();j=list(data['populations']).index(parent)
  ac,called=counts(eligible)
  if not np.array_equal(ac,data['ac'][:,j]) or not np.array_equal(called,data['called'][:,j]):raise ValueError('Parent count mismatch: '+parent)
  selected=select_ids(fam.loc[eligible,1].tolist(),parent,n);indices=fam.index[fam[1].isin(selected)].to_numpy()
  ac,called=counts(indices)
  data['ac']=np.column_stack([data['ac'],ac]);data['called']=np.column_stack([data['called'],called]);data['populations']=np.append(data['populations'],pop)
  entry=dict(id=pop,label=label,region='Europeu',n=n,subset_of=parent,source='AADR v66 — verified original HO counts',
   selection_seed=SEED,selection_method='first n SHA-256(seed:parent:normalized public ID); independent of genotypes and ancestry estimates',
   selected_ids_sha256=hashlib.sha256('\n'.join(sorted(selected)).encode()).hexdigest())
  catalog.append(entry);audits.append(dict(id=pop,subset_of=parent,n=n,parent_counts_verified=True,selected_ids_sha256=entry['selected_ids_sha256']))
 catalog.sort(key=lambda p:p['id']);np.savez_compressed(path,**data)
 (folder/'populacoes.json').write_text(json.dumps(catalog,ensure_ascii=False,indent=2));pd.DataFrame(catalog).to_csv(folder/'populacoes.csv',index=False)
 manifest.update(version='1.27.1',n_populations=len(catalog),n_individuals=sum(p['n'] for p in catalog),panel_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
 manifest['restricted_subsets']=dict(seed=SEED,parent_panel_sha256=previous.get('parent_panel_sha256',before),source_bed_sha256=manifest['bed_sha256'],cohorts=audits,
  note='Alternative views of existing participants; not new independent references. Experimental sensitivity preset, not validated calibration. Smaller n does not guarantee smaller coefficients.')
 (folder/'manifesto.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
 print(json.dumps(audits))
if __name__=='__main__':extend(sys.argv[1])
