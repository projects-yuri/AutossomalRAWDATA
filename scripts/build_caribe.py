"""Build Caribbean aggregate counts, without any target kit.
python scripts/build_caribe.py path/ho_merged_plink path/metadata.janno.txt
"""
from pathlib import Path
import base64
import hashlib
import json
import sys
import zlib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import caribe as cb
from cone_sul import transversion_mask
from build_turquia_caucaso import EXPECTED, digest
from import_cone_sul import SEED
from import_north_africa_controlled import select_ids, normalize

# FAM and Janno labels must both agree. For each geographic group select
# up to five people by measured transversion coverage, with fixed tie-break.
GROUPS = {
    'Caribe_Cuba': ('Cuba', ['Cuba_PreCeramic.AG'], ['Cuba_PreCeramic'], 5),
    'Caribe_Dominicana': ('Dominican Republic', ['Dominican_Ceramic.AG','Dominican_Samana_Ceramic.AG'],
        ['DominicanRepublic_Ceramic','DominicanRepublic_LateCeramic','DominicanRepublic_Samana_Ceramic'], 5),
    'Caribe_PuertoRico': ('Puerto Rico', ['PuertoRico_Ceramic.AG'], ['PuertoRico_Ceramic'], 5),
    'Caribe_Bahamas': ('Bahamas', ['Bahamas_AbacoIsl_Ceramic.AG','Bahamas_Ceramic.AG','Bahamas_SouthAndros_Ceramic.AG'],
        ['Bahamas_Abaco_Ceramic','Bahamas_Long_Ceramic','Bahamas_Andros_Ceramic'], 4),
    'Caribe_SaintLucia': ('Saint Lucia', ['SaintLucia_Lavoutte_Ceramic.AG'], ['SaintLucia_Ceramic'], 2),
    'Caribe_Curacao': ('Curacao', ['Curacao_Ceramic.AG'], ['Curacao_Ceramic'], 2),
}


def build(prefix, janno):
    folder = ROOT/'referencias'
    manifest = json.loads((folder/'manifesto.json').read_text())
    paths = {k:Path(prefix).with_suffix('.'+k) for k in ('fam','bim','bed')}
    paths.update(janno=Path(janno), parent=folder/'painel_contagens.npz')
    for key, expected in dict(EXPECTED,bed=manifest['bed_sha256'],parent=manifest['panel_sha256']).items():
        if digest(paths[key]) != expected:
            raise ValueError('Unexpected input: '+key)
    with np.load(paths['parent'],allow_pickle=False) as f:
        z = {k:f[k] for k in f.files}
    fam = pd.read_csv(paths['fam'],sep=r'\s+',header=None,dtype=str)
    meta = pd.read_csv(janno,sep='\t',dtype=str,keep_default_na=False)
    x = fam.join(meta.set_index('AADR_Genetic_ID'),on=1,validate='many_to_one')
    bim = pd.read_csv(paths['bim'],sep=r'\s+',header=None)
    loci = np.flatnonzero(bim[0].between(1,22))
    for col, key in enumerate(('chr','rsid','map_morgans','pos','a1','a2')):
        np.testing.assert_array_equal(bim.iloc[loci,col].to_numpy(),z[key])
    stride = (len(fam)+3)//4
    with paths['bed'].open('rb') as f:
        if f.read(3)!=b'\x6c\x1b\x01' or paths['bed'].stat().st_size!=3+len(bim)*stride:
            raise ValueError('Invalid SNP-major BED')
    bed = np.memmap(paths['bed'],dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
    tv = transversion_mask(z)
    def bits(indices):
        j=np.asarray(indices)
        return (bed[np.ix_(loci,j//4)]>>(2*(j%4)))&3
    def id_digest(indices):
        return hashlib.sha256('\n'.join(sorted(fam.loc[indices,1])).encode()).hexdigest()
    entries, columns, seen = [], [], set()
    def add(ids,entry):
        names=set(x.loc[ids,'AADR_Individual_ID'])
        if len(names)!=len(ids) or names & seen or '..' in names:
            raise ValueError('Duplicate or unknown individual')
        seen.update(names)
        calls=bits(ids)
        if entry['ploidy']==1 and (calls==2).any():
            raise ValueError('Heterozygote in pseudohaploid cohort')
        ac=np.array([2,0,1,0],dtype=np.uint8)[calls].sum(1)
        called=(calls!=1).sum(1)
        columns.extend([ac,called])
        entry.update(n=len(ids),selected_ids_sha256=id_digest(ids),
                     publications=sorted(set(x.loc[ids,'AADR_Publication_DOI'])))
        entries.append(entry)
    passed=(x.AADR_Assessment=='Pass')&(x.AADR_Assessment_Warnings=='..')&(x.AADR_Family_Relations=='..')
    end=pd.to_numeric(x.Date_BC_AD_Stop,errors='coerce')
    for key,(entity,pops,groups,n) in GROUPS.items():
        sample=x[passed & (end<1492) & (x.Genotype_Ploidy=='haploid') &
                 (x.AADR_Political_Entity==entity) & x[0].isin(pops) & x.Group_Name.isin(groups)].copy()
        sample['cov']=(bits(sample.index)[tv]!=1).mean(0)
        sel=sample[sample['cov']>=.70].sort_values(['cov',1],ascending=[False,True]).head(5)
        if len(sel)!=n:
            raise ValueError('Unexpected cohort size: '+key)
        add(sel.index.tolist(),dict(id=key,label=cb.ISLANDS[key],region='Indígena americano',ploidy=1,
            period='precolonial',source='AADR v66 HO',original_populations=sorted(set(sel[0])),
            groups=sorted(set(sel.Group_Name)),latest_date_ce=int(end.loc[sel.index].max()),
            minimum_tv_coverage=float(sel['cov'].min())))
    parent='Turkish_Jew.HO'
    candidates=x.index[passed & (x[0]==parent) & (x.Group_Name=='Jew_Turkish') &
                       (x.AADR_Date_Mean_BP=='0') & (x.Genotype_Ploidy=='diploid')]
    order=sorted(candidates,key=lambda i:hashlib.sha256((SEED+':'+parent+':'+fam.loc[i,1]).encode()).hexdigest())
    old=json.loads((folder/'cone_sul_counts.json').read_text())
    pool=next(c for c in old['cohorts'] if c['id']=='ConeSul_TurkishJew4')
    if id_digest(order[:4])!=pool['selected_ids_sha256']:
        raise ValueError('Southern Cone pool mismatch')
    add(order[:2],dict(id=cb.SEPHARDIC,label=cb.SEPHARDIC_PROXY,region=cb.LEGACY_JEWISH_SECTION,ploidy=2,
        subset_of=pool['id'],source='AADR v66 HO',selection_seed=SEED,
        selection_method='First two in the original four-person Southern Cone hash order'))
    # Freeze the original Caribbean cohorts before building the singleton extension.
    caribbean = (entries, columns)
    entries, columns = [], []
    seen.clear()
    north = 'Ásia Ocidental e Norte da África'
    eligible = passed & (x.AADR_Date_Mean_BP=='0') & (x.Genotype_Ploidy=='diploid')
    def single(key, label, indices, parent_id, region):
        i = indices[0]
        if not eligible.loc[i]:
            raise ValueError('Ineligible modern reference')
        add([i],dict(id=key, label=label,region=region,ploidy=2,subset_of=parent_id,
                     source='AADR v66 HO',selection_method='First person in the fixed parent selection order'))
    single(cb.DOM_JEWISH,'Referência judaica',order,cb.SEPHARDIC,cb.LEGACY_JEWISH_SECTION)
    parent='Moroccan.HO'
    morocco=sorted(x.index[x[0]==parent],key=lambda i:hashlib.sha256(
        (SEED+':'+parent+':'+fam.loc[i,1]).encode()).hexdigest())
    pool=next(c for c in old['cohorts'] if c['id']=='ConeSul_Moroccan4')
    if id_digest(morocco[:4])!=pool['selected_ids_sha256']:
        raise ValueError('Moroccan selection mismatch')
    single(cb.DOM_MOROCCO,'Marrocos',morocco,pool['id'],north)
    parent='Algerian.HO'
    alg=select_ids(fam.loc[fam[0]==parent,1].tolist(),parent)
    prior=json.loads((folder/'north_africa_controlled.json').read_text())
    pool=next(c for c in prior['cohorts'] if c['id']=='Algerian_Controlled3.HO')
    if hashlib.sha256('\n'.join(sorted(map(normalize,alg))).encode()).hexdigest()!=pool['selected_ids_sha256']:
        raise ValueError('Algerian selection mismatch')
    single(cb.DOM_ALGERIA,'Argélia',fam.index[fam[1]==alg[0]],pool['id'],north)
    write_counts(folder,'dominicano',entries,columns,manifest,len(loci))
    write_counts(folder,'caribe',*caribbean,manifest,len(loci))


def write_counts(folder,key,entries,columns,manifest,n_markers):
    raw=np.column_stack(columns).astype(np.uint8).tobytes()
    result=dict(parent_panel_sha256=manifest['panel_sha256'],source_bed_sha256=manifest['bed_sha256'],
        source_hashes=EXPECTED,marker_count=n_markers,cohorts=entries,doi=manifest['doi'],
        ancient_selection='AADR v66 HO, Pass, haploid, no listed relatives or warnings, interval ending before 1492 CE, at least 70% transversion coverage. Up to five per group by coverage.',
        data_sha256=hashlib.sha256(raw).hexdigest(),data_encoding='base64(zlib(uint8 row-major doubled A1 dosage, called persons per cohort))',
        data=base64.b64encode(zlib.compress(raw,9)).decode('ascii'))
    if key=='dominicano':
        result.pop('ancient_selection')
    (folder/(key+'_counts.json')).write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    for entry in entries:
        print(entry['id'],entry['n'],entry.get('minimum_tv_coverage'))

if __name__=='__main__':
    build(*sys.argv[1:])
