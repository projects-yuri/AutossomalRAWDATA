"""Ashkenazi reference controls, with no coefficient caps or selected outcomes."""
import perfis as pf
from copy import copy, deepcopy
from pathlib import Path
import hashlib, io
import numpy as np
import pandas as pd

from ancestralidade import harmonize, jewish_source
from revisao_europeia import _compare

ASH_LABEL='Judeu Ashkenazi'
ASH_POPULATION='Jew_Ashkenazi.HO'
ASH_OMISSION_POPULATION='Jew_Ashkenazi_Omit06.HO'
SEPH_LABEL='Judeu Sefardita — MENA & Europa'


def ashkenazi_variants(sources):
    groups={s['label']:s for s in sources}
    if (ASH_LABEL not in groups or SEPH_LABEL not in groups or
            groups[ASH_LABEL]['populations'] != [ASH_POPULATION]):
        raise ValueError('O controle Ashkenazi requer a coorte Ashkenazi padrão e uma fonte sefardita.')
    base=deepcopy(sources)
    variants=[('Ashkenazi — referências atuais',base)]
    for title,replacement in [('Ashkenazi com núcleo sefardita de 20',jewish_source(intermediate=True)),
                              ('Ashkenazi com grupo sefardita de 36',jewish_source())]:
        variant=[deepcopy(replacement) if s['label']==SEPH_LABEL else deepcopy(s) for s in base]
        variants.append((title,variant))
    variants.append(('Controle sem referência Ashkenazi',[deepcopy(s) for s in base if s['label']!=ASH_LABEL]))
    return variants


def compare_ashkenazi(panel, raw, config, filename='raw.txt', progress=None, marker_ids=None):
    variants=ashkenazi_variants(config['sources'])
    if ASH_OMISSION_POPULATION in panel.index:
        omitted=deepcopy(config['sources'])
        next(s for s in omitted if s['label']==ASH_LABEL)['populations']=[ASH_OMISSION_POPULATION]
        variants.append(('Ashkenazi — omissão experimental da referência 6',omitted))
    ids,_,_=harmonize(panel,raw,filename,config['build'])
    common=np.ones(len(ids),dtype=bool)
    for _,sources in variants:
        _,coverage,_=pf.analysis_panel(panel,sources,**pf.options_for(config,sources)).frequencies(sources,coverage=config['reference_min_coverage'])
        common&=(coverage[ids]>=config['reference_min_coverage']).all(1)
    if marker_ids is not None:
        common&=np.isin(ids,marker_ids)
    compared=_compare(panel,raw,config,filename,variants,ids[common],progress)
    for row,analysis in zip(compared['rows'],compared['analyses']):
        values={x['source']:x['percent'] for x in analysis['rows']}
        row['sephardic']=values[SEPH_LABEL]
        row['jewish_reference_total']=(row['ashkenazi'] or 0)+row['sephardic']
    included=compared['rows'][:3]
    return dict(**compared,raw_sha256=hashlib.sha256(raw).hexdigest(),
        panel_sha256=panel.manifest['panel_sha256'],
        sensitivity_range=[min(r['ashkenazi'] for r in included),max(r['ashkenazi'] for r in included)],
        interpretation='Conditional reference affinity only. Pool changes measure competition, not the true destination of ancestry. Omission is not an estimated zero. No model is selected because it lowers Ashkenazi; no percentage is capped or reassigned.')


def ashkenazi_leave_one_out_panels(panel, prefix):
    """Audit all eight references; no participants chosen by the target's results.

    The source stays outside the app. Derived seven-person count panels are
    temporary in-memory views, with exact NPZ checksums and full provenance.
    Ignore_* source families are never included. Individual genotypes are not
    written into the application or its outputs.
    """
    prefix=Path(prefix)
    digest=hashlib.sha256()
    with prefix.with_suffix('.bed').open('rb') as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b''):digest.update(chunk)
    if digest.hexdigest()!=panel.manifest['bed_sha256']:
        raise ValueError('Original BED checksum mismatch')
    fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
    bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,names=['chr','rsid','map','pos','a1','a2'])
    rows=np.flatnonzero(bim.chr.between(1,22))
    for field in ['rsid','chr','pos','a1','a2']:
        if not np.array_equal(bim[field].to_numpy()[rows],panel.z[field]):
            raise ValueError('Original marker mismatch: '+field)
    eligible=fam.index[fam[0]==ASH_POPULATION].to_numpy()
    if len(eligible)!=8 or len(set(fam.loc[eligible,1]))!=8:
        raise ValueError('Expected eight distinct non-ignored Ashkenazi references')
    eligible=sorted(eligible,key=lambda i:hashlib.sha256(str(fam.loc[i,1]).encode()).hexdigest())
    stride=(len(fam)+3)//4
    if prefix.with_suffix('.bed').stat().st_size!=3+len(bim)*stride:
        raise ValueError('Invalid BED dimensions')
    with prefix.with_suffix('.bed').open('rb') as stream:
        if stream.read(3)!=b'\x6c\x1b\x01':raise ValueError('Unexpected BED format')
    bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(len(bim),stride))
    selected=np.array(eligible)
    bits=(bed[np.ix_(rows,selected//4)]>>(2*(selected%4)))&3
    called=(bits!=1).astype(np.uint16)
    dosage=np.array([2,0,1,0],dtype=np.uint16)[bits]
    j=panel.index[ASH_POPULATION]
    if (not np.array_equal(dosage.sum(1),panel.z['ac'][:,j]) or
            not np.array_equal(called.sum(1),panel.z['called'][:,j])):
        raise ValueError('Ashkenazi parent counts differ from the original source')
    for k in range(8):
        variant=copy(panel)
        variant.catalog=deepcopy(panel.catalog)
        variant.catalog_by_id={p['id']:p for p in variant.catalog}
        variant.catalog_by_id[ASH_POPULATION]['n']=7
        variant.z=dict(panel.z,ac=panel.z['ac'].copy(),called=panel.z['called'].copy())
        variant.z['ac'][:,j]-=dosage[:,k]
        variant.z['called'][:,j]-=called[:,k]
        content=io.BytesIO();np.savez_compressed(content,**variant.z)
        variant.manifest=deepcopy(panel.manifest)
        variant.manifest.update(panel_sha256=hashlib.sha256(content.getvalue()).hexdigest(),
            n_individuals=panel.manifest['n_individuals']-1,
            derived_from_panel_sha256=panel.manifest['panel_sha256'],
            temporary_reference_variant=dict(method='Leave exactly one of eight Ashkenazi references out; all eight exclusions audited',
                index=k+1,removed_id_sha256=hashlib.sha256(str(fam.loc[eligible[k],1]).encode()).hexdigest(),
                source_bed_sha256=panel.manifest['bed_sha256'],parent_counts_verified=True,
                not_persisted=True,ignored_source_families_excluded=True))
        variant.models=deepcopy(panel.models)
        yield variant,dict(index=k+1,dosage=dosage[:,k],called=called[:,k])
