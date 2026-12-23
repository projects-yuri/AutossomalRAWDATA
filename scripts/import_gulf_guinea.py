"""Extract two Mende.DG individuals from the pinned original AADR HO BED."""
from pathlib import Path
import base64, hashlib, json, sys, zlib
import numpy as np
import pandas as pd

def build(prefix):
    folder=Path(__file__).resolve().parents[1]/'referencias'
    prefix=Path(prefix)
    m=json.loads((folder/'manifesto.json').read_text())
    path=folder/'painel_contagens.npz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==m['panel_sha256']
    assert hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()==m['bed_sha256']
    with np.load(path,allow_pickle=False) as z:
        fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
        bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,names=['chr','rsid','map','pos','a1','a2'])
        rows=np.flatnonzero(bim.chr.between(1,22))
        for field in ('rsid','chr','pos','a1','a2'):
            assert np.array_equal(bim[field].to_numpy()[rows],z[field]),field
        idx=fam.index[fam[0]=='Mende.DG'].to_numpy()
        assert len(idx)==2 and fam.loc[idx,1].nunique()==2
        assert not set(fam.loc[idx,1])&set(fam.loc[~fam.index.isin(idx),1])
        stride=(len(fam)+3)//4
        assert prefix.with_suffix('.bed').stat().st_size==3+len(bim)*stride
        with prefix.with_suffix('.bed').open('rb') as f:assert f.read(3)==b'\x6c\x1b\x01'
        bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
        bits=(bed[np.ix_(rows,idx//4)]>>(2*(idx%4)))&3
        ac=np.array([2,0,1,0],dtype=np.uint16)[bits].sum(1)
        called=(bits!=1).sum(1)
        raw=np.column_stack([ac,called]).astype(np.uint8).tobytes()
        catalog=json.loads((folder/'populacoes.json').read_text())
        region=next(x['region'] for x in catalog if x['id']=='Mende.HO')
        ids=fam.loc[idx,1]
        doc=dict(parent_panel_sha256=m['panel_sha256'],source_bed_sha256=m['bed_sha256'],marker_count=len(rows),
                 cohorts=[dict(id='Mende.DG',label='Mende',region=region,n=2,source='AADR v66 — original HO BED',
                     selection_method='all members of published Mende.DG group; distinct IDs from Mende.HO',
                     selected_ids_sha256=hashlib.sha256('\n'.join(sorted(ids)).encode()).hexdigest())],
                 data_sha256=hashlib.sha256(raw).hexdigest(),
                 data_encoding='base64(zlib(uint8 row-major doubled A1 dosage, called persons per cohort))',
                 data=base64.b64encode(zlib.compress(raw,9)).decode('ascii'))
        (folder/'gulf_guinea_counts.json').write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
        print('Mende.DG:',len(idx),'individuals;',int((called==2).sum()),'fully called SNPs')
if __name__=='__main__':build(sys.argv[1])
