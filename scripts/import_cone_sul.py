"""Rebuild aggregate counts from the pinned original public AADR HO BED.

Modern subsets are selected by fixed hash; ancient cohorts are selected by
pre-contact date, geographic documentation and published group membership,
excluding relatives/contamination flags, with coverage-only QC. No target RAW.
"""
from pathlib import Path
import base64,hashlib,json,sys,zlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
SEED='cone-sul-colonial-v1'
MODERN=[
 ('ConeSul_Yoruba5','Yoruba.HO',5,'Yoruba'),
 ('ConeSul_Esan3','ESN.HO',3,'Esan'),
 ('ConeSul_Mandenka3','Mandenka.HO',3,'Mandenka'),
 ('ConeSul_BantuKenya3','BantuKenya.HO',3,'Bantu do Quênia'),
 ('ConeSul_Mbuti3','Mbuti.HO',3,'Mbuti'),
 ('ConeSul_Juhoan2','Ju_hoan_North.HO',2,"Juǀ’hoan North"),
 ('ConeSul_Moroccan4','Moroccan.HO',4,'Marroquinos'),
 ('ConeSul_TurkishJew4','Turkish_Jew.HO',4,'Judeus da Turquia'),
]
IMMIGRANTS=[
 ('ConeSul_ItalianCampania3','Italian_Campania.HO',3,'Campânia'),
 ('ConeSul_FrenchBrittany6','French_Brittany.HO',6,'Bretanha francesa'),
]
ANCIENT=[
 ('ConeSul_Chile_Precolonial','Chile — pré-colonial', ['Chile_Conchali_700BP.AG','Chile_Patagonia_1200BP.SG','Chile_HosteIsland_800BP.SG','Chile_WesternArchipelago_Kaweskar_800BP.SG','Chile_Yamana_BeagleChannel_800BP.SG'],
  'Posth et al. 2018, doi:10.1016/j.cell.2018.10.027; de la Fuente et al. 2018, doi:10.1073/pnas.1715688115; AADR v66'),
 ('ConeSul_Argentina_Precolonial','Argentina — pré-colonial', ['Argentina_Central_Hills_Calamuchita_700BP.TW','Argentina_Central_Plains_MarChiquita_700BP.TW','Argentina_Northwest_NorthernPuna_Cochinoca_700BP.TW','Argentina_Northwest_SubandeanValleys_Belen_700BP.TW','Argentina_ParanaRiver_MiddleParanaSaladoRivers_800BP.TW'],
  'Maravall-López et al. 2025, doi:10.1038/s41586-025-09731-3; AADR v66'),
 ('ConeSul_Uruguay_Precolonial','Uruguai — pré-colonial', ['Uruguay_Rocha_PreColonial.SG'],
  'Lindo et al. 2022, doi:10.1093/pnasnexus/pgac047; AADR v66'),
]
def extend(prefix,immigrants=False):
    prefix=Path(prefix);folder=ROOT/'referencias'
    manifest=json.loads((folder/'manifesto.json').read_text());path=folder/'painel_contagens.npz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==manifest['panel_sha256']
    assert hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()==manifest['bed_sha256']
    with np.load(path,allow_pickle=False) as f:z={k:f[k] for k in f.files}
    fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
    bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,names=['chr','rsid','map','pos','a1','a2'])
    rows=np.flatnonzero(bim.chr.between(1,22))
    for field in ('rsid','chr','pos','a1','a2'):
        assert np.array_equal(bim[field].to_numpy()[rows],z[field]),field
    stride=(len(fam)+3)//4
    assert prefix.with_suffix('.bed').stat().st_size==3+len(bim)*stride
    with prefix.with_suffix('.bed').open('rb') as f:assert f.read(3)==b'\x6c\x1b\x01'
    bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
    catalog={p['id']:p for p in json.loads((folder/'populacoes.json').read_text())}
    def bits(i):return (bed[np.ix_(rows,i//4)]>>(2*(i%4)))&3
    def counts(b):return np.array([2,0,1,0],dtype=np.uint16)[b].sum(1),(b!=1).sum(1)
    def digest(idx):return hashlib.sha256('\n'.join(sorted(fam.loc[idx,1])).encode()).hexdigest()
    cohorts=[];arrays=[]
    seed='cone-sul-modern-v1' if immigrants else SEED
    for name,parent,n,label in (IMMIGRANTS if immigrants else MODERN):
        idx=fam.index[fam[0]==parent].to_numpy();j=list(z['populations']).index(parent)
        ac,called=counts(bits(idx))
        assert np.array_equal(ac,z['ac'][:,j]) and np.array_equal(called,z['called'][:,j]),parent
        picked=np.array(sorted(idx,key=lambda i:hashlib.sha256((seed+':'+parent+':'+fam.loc[i,1]).encode()).hexdigest())[:n])
        ac,called=counts(bits(picked))
        arrays.extend([ac,called])
        cohorts.append(dict(id=name,label=label,region=catalog[parent]['region'],n=n,subset_of=parent,source='AADR v66 — original HO BED',
                            selection_seed=seed,selection_method='fixed hash of public ID; no genotype or fit selection',selected_ids_sha256=digest(picked)))
    for name,label,groups,source in ([] if immigrants else ANCIENT):
        idx=fam.index[fam[0].isin(groups)].to_numpy()
        b=bits(idx);assert not (b==2).any(),'Expected pseudohaploid calls'
        # One high-coverage independent individual per documented group;
        # selection among passing individuals is fixed by public ID hash.
        # Uruguay has only one independent record and must remain optional.
        minimum=.15 if 'Uruguay' in name else .75 if 'Chile' in name else .85
        eligible=idx[(b!=1).mean(axis=0)>=minimum]
        picked=np.array([min([i for i in eligible if fam.loc[i,0]==group],
            key=lambda i:hashlib.sha256((SEED+':'+group+':'+fam.loc[i,1]).encode()).hexdigest()) for group in groups])
        b=bits(picked)
        assert len(picked)==(1 if 'Uruguay' in name else 5),(name,len(picked))
        ac,called=counts(b);arrays.extend([ac,called])
        cohorts.append(dict(id=name,label=label,region='Indígena americano',n=len(picked),ploidy=1,period='precolonial',source=source,
          original_populations=groups,selection_method=f'published pre-contact groups, unrelated unflagged members, marker coverage >= {minimum:.0%}; one passing member per group by fixed ID hash',
          selected_ids_sha256=digest(picked)))
    packed=np.column_stack(arrays).astype(np.uint8).tobytes()
    doc=dict(parent_panel_sha256=manifest['panel_sha256'],source_bed_sha256=manifest['bed_sha256'],marker_count=len(rows),cohorts=cohorts,
      data_sha256=hashlib.sha256(packed).hexdigest(),data_encoding='base64(zlib(uint8 row-major doubled A1 dosage, called persons per cohort))',
      data=base64.b64encode(zlib.compress(packed,9)).decode('ascii'))
    (folder/('cone_sul_immigrants.json' if immigrants else 'cone_sul_counts.json')).write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
    for p,c in zip(cohorts,arrays[1::2]):print(p['id'],p['n'], 'complete loci:',int((c==p['n']).sum()))

if __name__=='__main__':extend(sys.argv[1],immigrants='--immigrants' in sys.argv[2:])
