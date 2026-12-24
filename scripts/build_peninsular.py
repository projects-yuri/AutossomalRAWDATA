"""Rebuild the additional Castile and León count column from the pinned HO and Janno inputs."""
import base64
import hashlib
import json
from pathlib import Path
import sys
import zlib
import numpy as np
import pandas as pd
from build_turquia_caucaso import ROOT, EXPECTED, digest


def build(prefix,metadata):
    folder=ROOT/'referencias'
    m=json.loads((folder/'manifesto.json').read_text())
    paths={k:Path(prefix).with_suffix('.'+k) for k in ('bed','bim','fam')}
    paths.update(janno=Path(metadata),panel=folder/'painel_contagens.npz')
    for k,v in dict(EXPECTED,bed=m['bed_sha256'],panel=m['panel_sha256']).items():
        if digest(paths[k])!=v:
            raise ValueError('Unexpected input: '+k)
    fam=pd.read_csv(paths['fam'],sep=r'\s+',header=None,dtype=str)
    meta=pd.read_csv(paths['janno'],sep='\t',dtype=str,keep_default_na=False)
    x=fam.join(meta.set_index('AADR_Genetic_ID'),on=1,validate='many_to_one')
    # Both assays have a legacy Basque family label. Use only the person
    # specifically classified as Spanish in Castilla y León by the source metadata.
    selected=x[x[0].isin(['Basque.DG','Basque.HO']) & (x.Group_Name=='Spanish') &
               (x.AADR_Political_Entity=='Spain') & (x.AADR_Locality=='Castilla y León') &
               (x.AADR_Date_Mean_BP=='0') & (x.Genotype_Ploidy=='diploid') &
               (x.AADR_Assessment=='Pass') & (x.AADR_Assessment_Warnings=='..') &
               (x.AADR_Family_Relations=='..')]
    if set(selected[0])!={'Basque.DG','Basque.HO'} or len(selected)!=2 or selected.AADR_Individual_ID.nunique()!=1:
        raise ValueError('Unexpected identity or locality')
    identity=selected.AADR_Individual_ID.iloc[0]
    if identity in ('','..') or len(x[x.AADR_Individual_ID==identity])!=2:
        raise ValueError('Duplicate or missing identity')
    bim=pd.read_csv(paths['bim'],sep=r'\s+',header=None)
    loci=np.flatnonzero(bim[0].between(1,22))
    with np.load(paths['panel'],allow_pickle=False) as panel:
        for j,field in enumerate(('chr','rsid','map_morgans','pos','a1','a2')):
            np.testing.assert_array_equal(bim.iloc[loci,j].to_numpy(),panel[field])
    stride=(len(fam)+3)//4
    bed=np.memmap(paths['bed'],dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
    def bits(family):
        i=selected.index[selected[0]==family][0]
        return (bed[loci,i//4]>>(2*(i%4)))&3
    a,b=bits('Basque.DG'),bits('Basque.HO')
    shared=(a!=1)&(b!=1)
    concordance=float((a[shared]==b[shared]).mean())
    if shared.sum()<10000 or concordance<.98:
        raise ValueError('Assay concordance too low')
    # Select the HO assay so the panel can enforce its subset relationship.
    a=b
    ix=fam.index[fam[0]=='Basque.HO'].to_numpy()
    calls=(bed[np.ix_(loci,ix//4)]>>(2*(ix%4)))&3
    with np.load(paths['panel'],allow_pickle=False) as panel:
        col=list(panel['populations']).index('Basque.HO')
        np.testing.assert_array_equal((calls!=1).sum(1),panel['called'][:,col])
        np.testing.assert_array_equal(np.array([2,0,1,0])[calls].sum(1),panel['ac'][:,col])
    raw=np.column_stack((np.array([2,0,1,0],dtype=np.uint8)[a],a!=1)).astype(np.uint8).tobytes()
    entry=dict(id='IberiaV66_LeonExtra',label='Castela e Leão',region='Europeu',n=1,ploidy=2,
               source='AADR v66 HO',group='Spanish',locality='Castilla y León',subset_of='Basque.HO',
               duplicate_excluded='Basque.DG',shared_calls=int(shared.sum()),concordance=concordance,
               selected_ids_sha256=hashlib.sha256(identity.encode()).hexdigest())
    doc=dict(parent_panel_sha256=m['panel_sha256'],source_bed_sha256=m['bed_sha256'],source_hashes=EXPECTED,
             marker_count=len(loci),cohorts=[entry],data_sha256=hashlib.sha256(raw).hexdigest(),
             data_encoding='base64(zlib(uint8 A1 count, called people))',data=base64.b64encode(zlib.compress(raw,9)).decode('ascii'))
    (folder/'iberia_leon.json').write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
    print(int((a!=1).sum()),int(shared.sum()),concordance)


if __name__=='__main__':
    build(*sys.argv[1:])
