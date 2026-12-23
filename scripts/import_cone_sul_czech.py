"""Recount one Czech reference from the existing, fixed two-person subset."""
import base64, hashlib, json, sys, zlib
from pathlib import Path
import numpy as np
import pandas as pd
from extend_restricted_subsets import select_ids, SEED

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
        assert not fam[1].duplicated().any()
        candidates=fam.loc[fam[0]=='Czech.HO',1].tolist()
        chosen=select_ids(candidates,'Czech.HO',2)
        stride=(len(fam)+3)//4
        assert prefix.with_suffix('.bed').stat().st_size==3+len(bim)*stride
        with prefix.with_suffix('.bed').open('rb') as f:assert f.read(3)==b'\x6c\x1b\x01'
        bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
        def counts(ids):
            idx=fam.index[fam[1].isin(ids)].to_numpy()
            bits=(bed[np.ix_(rows,idx//4)]>>(2*(idx%4)))&3
            return np.array([2,0,1,0],dtype=np.uint16)[bits].sum(1),(bits!=1).sum(1)
        for cohort,ids in [('Czech.HO',candidates),('Czech_Restricted2.HO',chosen)]:
            j=list(z['populations']).index(cohort)
            a,c=counts(ids)
            assert np.array_equal(a,z['ac'][:,j]) and np.array_equal(c,z['called'][:,j]),cohort
        a,c=counts(chosen[:1])
        raw=np.column_stack([a,c]).astype(np.uint8).tobytes()
        doc=dict(parent_panel_sha256=m['panel_sha256'],source_bed_sha256=m['bed_sha256'],marker_count=len(rows),
            cohorts=[dict(id='ConeSul_Czech1',label='Tchecos',region='Europeu',n=1,subset_of='Czech_Restricted2.HO',
                source='AADR v66 — original verified HO BED',selection_seed=SEED,
                selection_method='first individual by original fixed public-ID hash order, validated against the two-person subset',
                selected_ids_sha256=hashlib.sha256(chosen[0].encode()).hexdigest())],
            data_sha256=hashlib.sha256(raw).hexdigest(),
            data_encoding='base64(zlib(uint8 row-major doubled A1 dosage, called persons per cohort))',
            data=base64.b64encode(zlib.compress(raw,9)).decode('ascii'))
        (folder/'cone_sul_czech.json').write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
        print('ConeSul_Czech1:',int(c.sum()),'called SNPs')
if __name__=='__main__':build(sys.argv[1])
