"""Recount three genuine modern individuals per cohort from the pinned HO BED.

Selection is fixed before examining genotypes, with no personal RAW target.
Only aggregated allele counts are exported. Original NPZ and catalog stay intact.
"""
from pathlib import Path
import base64, hashlib, json, sys, zlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
SEED='north-africa-controlled-v1'
COHORTS=[('Mozabite_Controlled3.HO','Mozabite.HO','Mozabite',21),
         ('Algerian_Controlled3.HO','Algerian.HO','Algerian',7)]

def normalize(x):
    return x.removesuffix('.HO').removesuffix('.DG')

def select_ids(ids,parent,n=3):
    if len(set(map(normalize,ids)))!=len(ids) or len(ids)<n:
        raise ValueError('Expected distinct normalized reference identifiers')
    return sorted(ids,key=lambda x:hashlib.sha256((SEED+':'+parent+':'+normalize(x)).encode()).hexdigest())[:n]

def extend(prefix):
    prefix=Path(prefix);folder=ROOT/'referencias'
    manifest=json.loads((folder/'manifesto.json').read_text())
    panel_path=folder/'painel_contagens.npz'
    assert hashlib.sha256(panel_path.read_bytes()).hexdigest()==manifest['panel_sha256']
    assert hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()==manifest['bed_sha256']
    with np.load(panel_path,allow_pickle=False) as z: data={k:z[k] for k in z.files}
    fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
    bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,names=['chr','rsid','map','pos','a1','a2'])
    rows=np.flatnonzero(bim.chr.between(1,22))
    for field in ('rsid','chr','pos','a1','a2'):
        if not np.array_equal(bim[field].to_numpy()[rows],data[field]):raise ValueError('Marker mismatch: '+field)
    stride=(len(fam)+3)//4
    assert prefix.with_suffix('.bed').stat().st_size==3+len(bim)*stride
    with prefix.with_suffix('.bed').open('rb') as handle: assert handle.read(3)==b'\x6c\x1b\x01'
    bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
    catalog=json.loads((folder/'populacoes.json').read_text())
    represented=set(data['populations'])|{p.get('original_population',p['id']) for p in catalog}
    represented_ids={normalize(x) for x in fam.loc[fam[0].isin(represented-{'Mozabite.HO'}),1]}
    def counts(indices):
        bits=(bed[np.ix_(rows,indices//4)]>>(2*(indices%4)))&3
        return np.array([2,0,1,0],dtype=np.uint8)[bits].sum(1), (bits!=1).sum(1)
    cohorts=[];arrays=[];selected_used=set()
    for new,parent,label,n_parent in COHORTS:
        eligible=fam.loc[fam[0]==parent,1]
        assert len(eligible)==n_parent
        eligible=eligible[~eligible.map(normalize).isin(represented_ids|selected_used)]
        selected=select_ids(eligible.tolist(),parent)
        selected_used.update(map(normalize,selected))
        indices=eligible.index[eligible.isin(selected)].to_numpy()
        assert len(indices)==3
        ac,called=counts(indices)
        info=dict(id=new,label=label,region='Ásia Ocidental e Norte da África',n=3,
                  original_population=parent,original_population_n=n_parent,
                  source='AADR v66 — original user-provided HO subset',
                  selection_seed=SEED,selection_method='first three SHA-256(seed:family:normalized ID)',
                  selected_ids_sha256=hashlib.sha256('\n'.join(sorted(map(normalize,selected))).encode()).hexdigest())
        if parent in data['populations']:
            j=list(data['populations']).index(parent)
            full_ac,full_called=counts(fam.index[fam[0]==parent].to_numpy())
            assert np.array_equal(full_ac,data['ac'][:,j])
            assert np.array_equal(full_called,data['called'][:,j])
            info.update(subset_of=parent,parent_counts_verified=True)
        cohorts.append(info)
        arrays.extend([ac,called])
        print(new,'n=3, complete loci:',int(np.sum(called==3)),'of',len(rows))
    # Four uint8 columns in fixed order: (A1 counts, called persons) per cohort.
    packed=np.column_stack(arrays).astype(np.uint8).tobytes()
    metadata=dict(parent_panel_sha256=manifest['panel_sha256'],source_bed_sha256=manifest['bed_sha256'],
                  marker_count=len(rows),cohorts=cohorts,
                  data_sha256=hashlib.sha256(packed).hexdigest(),
                  data_encoding='base64(zlib(uint8 row-major A1 allele count, called diploid individuals per cohort))',
                  data=base64.b64encode(zlib.compress(packed,9)).decode('ascii'))
    (folder/'north_africa_controlled.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__':extend(sys.argv[1])
