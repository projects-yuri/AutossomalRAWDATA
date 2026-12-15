"""Append actual PLINK population counts on the app's existing SNP coordinates.
No missing genotype is imputed, and no existing population is overwritten.
"""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

def append_groups(prefix,groups,source_info):
 prefix=Path(prefix);folder=ROOT/'referencias';path=folder/'painel_contagens.npz'
 with np.load(path,allow_pickle=False) as z:data={k:z[k] for k in z.files}
 cat=json.loads((folder/'populacoes.json').read_text());known=set(data['populations'])
 if any(g['id'] in known for g in groups):raise ValueError('Reference already imported')
 fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
 if fam[1].duplicated().any():raise ValueError('Repeated IDs in incoming reference')
 target={(rs,int(ch),int(pos)):i for i,(rs,ch,pos) in enumerate(zip(data['rsid'],data['chr'],data['pos']))}
 complement=str.maketrans('ACGT','TGCA');matches={};duplicates=set();offset=0
 qc={'position_and_rsid_matches':0,'compatible':0,'allele_mismatch':0,'ambiguous':0,'direct':0,'swapped':0,'complement':0,'complement_swapped':0}
 for chunk in pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,dtype=str,chunksize=100000):
  for j,(ch,rs,cm,pos,a1,a2) in enumerate(chunk.itertuples(index=False,name=None)):
   try:key=(rs,int(ch),int(pos))
   except ValueError:continue
   if key not in target:continue
   i=target[key];qc['position_and_rsid_matches']+=1
   if i in matches:duplicates.add(i);continue
   t1,t2=str(data['a1'][i]),str(data['a2'][i])
   if a1+a2 in ('AT','TA','CG','GC') or t1+t2 in ('AT','TA','CG','GC'):
    qc['ambiguous']+=1;continue
   pairs=[(a1,a2,False,'direct'),(a2,a1,True,'swapped'),
          (a1.translate(complement),a2.translate(complement),False,'complement'),
          (a2.translate(complement),a1.translate(complement),True,'complement_swapped')]
   for x,y,flip,kind in pairs:
    if (x,y)==(t1,t2):
     matches[i]=(offset+j,flip);qc[kind]+=1;break
   else:qc['allele_mismatch']+=1
  offset+=len(chunk)
 for i in duplicates:matches.pop(i,None)
 ordered=sorted(matches);rows=np.array([matches[i][0] for i in ordered]);flip=np.array([matches[i][1] for i in ordered])
 qc['compatible']=len(ordered);qc['duplicate_markers_excluded']=len(duplicates)
 if len(ordered)<200:raise ValueError(f'Only {len(ordered)} compatible reference SNPs')
 stride=(len(fam)+3)//4
 with prefix.with_suffix('.bed').open('rb') as f:assert f.read(3)==b'\x6c\x1b\x01'
 expected=3+offset*stride
 if prefix.with_suffix('.bed').stat().st_size!=expected:raise ValueError('BED dimensions do not match BIM/FAM')
 bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(offset,stride))
 for group in groups:
  if 'individuals' in group:ids=fam.index[fam[1].isin(group['individuals'])].to_numpy()
  else:ids=fam.index[fam[0].isin(group['families'])].to_numpy()
  if len(ids)==0:raise ValueError('No individuals for '+group['id'])
  bits=(bed[rows][:,ids//4]>>(2*(ids%4)))&3
  called=(bits!=1);dosage=np.array([2,0,1,0],dtype=np.uint16)[bits]
  dosage=np.where(flip[:,None]&called,2-dosage,dosage)
  ac=np.zeros(len(data['rsid']),dtype=np.uint16);nn=ac.copy()
  ac[ordered]=dosage.sum(1,dtype=np.uint16);nn[ordered]=called.sum(1,dtype=np.uint16)
  assert (ac<=2*nn).all()
  data['ac']=np.column_stack([data['ac'],ac]);data['called']=np.column_stack([data['called'],nn])
  data['populations']=np.append(data['populations'],group['id'])
  record=dict(id=group['id'],label=group['label'],region=group['region'],n=int(len(ids)),source=source_info['doi'],compatible_snps=len(ordered))
  cat.append(record)
 np.savez_compressed(path,**data);cat.sort(key=lambda p:p['id'])
 (folder/'populacoes.json').write_text(json.dumps(cat,ensure_ascii=False,indent=2))
 pd.DataFrame(cat).to_csv(folder/'populacoes.csv',index=False)
 manifest=json.loads((folder/'manifesto.json').read_text())
 manifest.update(n_populations=len(cat),n_individuals=sum(p['n'] for p in cat),panel_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
 source_info=dict(source_info,qc=qc,groups=[g['id'] for g in groups],individuals_added=sum(p['n'] for p in cat if p['id'] in {g['id'] for g in groups}))
 manifest.setdefault('external_sources',[]).append(source_info)
 (folder/'manifesto.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
 print(json.dumps(source_info,ensure_ascii=False,indent=2))
 return qc
