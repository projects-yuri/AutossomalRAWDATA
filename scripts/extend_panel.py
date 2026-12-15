"""Extend the included panel using an authorized copy of the original PLINK subset.
Usage: python scripts/extend_panel.py /path/to/ho_merged_plink
Only missing populations are appended; existing aggregate counts are unchanged.
"""
from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

def extend(prefix):
 folder=ROOT/'referencias';path=folder/'painel_contagens.npz'
 with np.load(path,allow_pickle=False) as z:data={k:z[k] for k in z.files}
 catalog=json.loads((folder/'populacoes.json').read_text())
 requested=[('IBS_CanaryIslands.HO','Canárias','Europeu'),('Igbo.DG','Igbo','Subsaariano'),('Kongo.DG','Kongo','Subsaariano')]
 additions=[(p,l,r) for p,l,r in requested if p not in data['populations']]
 if not additions:return
 prefix=Path(prefix)
 manifest=json.loads((folder/'manifesto.json').read_text())
 digest=hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()
 if digest!=manifest['bed_sha256']:raise ValueError('Original BED hash mismatch')
 fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
 bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,names=['chr','rsid','map','pos','a1','a2'])
 marker_ids=np.flatnonzero(bim.chr.between(1,22))
 assert np.array_equal(bim.rsid.to_numpy(dtype=str)[marker_ids],data['rsid'])
 assert np.array_equal(bim.a1.to_numpy(dtype=str)[marker_ids],data['a1'])
 assert np.array_equal(bim.a2.to_numpy(dtype=str)[marker_ids],data['a2'])
 stride=(len(fam)+3)//4
 with prefix.with_suffix('.bed').open('rb') as f:assert f.read(3)==b'\x6c\x1b\x01'
 bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
 existing=fam.loc[fam[0].isin(data['populations']),1].str.replace(r'\.(HO|DG)$','',regex=True)
 seen=set(existing)
 for pop,label,region in additions:
  ids=fam.index[fam[0]==pop].to_numpy()
  if len(ids)==0:raise ValueError('Missing actual population '+pop)
  names=fam.loc[ids,1].str.replace(r'\.(HO|DG)$','',regex=True)
  if set(names)&seen:raise ValueError('Duplicate individual across populations')
  seen.update(names)
  bits=(bed[marker_ids][:,ids//4]>>(2*(ids%4)))&3
  ac=np.array([2,0,1,0],dtype=np.uint16)[bits].sum(1,dtype=np.uint16)
  called=(bits!=1).sum(1,dtype=np.uint16)
  data['ac']=np.column_stack([data['ac'],ac]);data['called']=np.column_stack([data['called'],called])
  data['populations']=np.append(data['populations'],pop)
  catalog.append(dict(id=pop,label=label,region=region,n=int(len(ids))))
 np.savez_compressed(path,**data)
 catalog.sort(key=lambda p:p['id'])
 (folder/'populacoes.json').write_text(json.dumps(catalog,ensure_ascii=False,indent=2))
 pd.DataFrame(catalog).to_csv(folder/'populacoes.csv',index=False)
 manifest.update(version='1.3.0',n_populations=len(catalog),n_individuals=sum(p['n'] for p in catalog),panel_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
 manifest['description']='Subconjunto de loci HO atribuído ao AADR v66; referências modernas HO e duas populações DG. Não é o AADR completo.'
 manifest['missing_requested_populations']=['Açores','Ghana','Umbundu','Moçambique']
 manifest['added_populations']=[dict(id=p,label=l) for p,l,_ in requested]
 (folder/'manifesto.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
 print(json.dumps({k:manifest[k] for k in ['n_populations','n_individuals','panel_sha256']}))

if __name__=='__main__':extend(sys.argv[1])
