"""Joint reference sensitivity, without personal targets or automatic winners."""
from copy import deepcopy
from itertools import product
import hashlib
import numpy as np
from ancestralidade import (analyze, harmonize, JEWISH_POPULATIONS,
                            LATAM_MEDITERRANEAN_POPULATIONS, source)

ITALIAN = 'Península Itálica & Mediterrâneo'
JEWISH = 'Judeu Sefardita/Mizharim'
MEDITERRANEAN_JEWISH = ['Turkish_Jew.HO','Libyan_Jew.HO','Moroccan_Jew.HO',
                       'Tunisian_Jew.HO','Jew_Libyan.HO','Jew_Moroccan.HO']


def joint_variants(panel, sources):
    """Factorial controls: Iberian geography × Italian omission × Jewish pool.

    Geographic exclusions test sensitivity of a pooled mean. They do not label
    Basques or Canary Islanders as invalid references or optimize a person's fit.
    """
    groups={s['label']:s for s in sources}
    defaults={s['label']:s for s in panel.models['América Latina']}
    required=['Ibérico',JEWISH,'Judeu Ashkenazi']
    if any(k not in groups or set(groups[k]['populations'])!=set(defaults[k]['populations'])
           or groups[k].get('optional_populations')!=defaults[k].get('optional_populations') for k in required):
        raise ValueError('A revisão conjunta requer os grupos ibérico e judaicos padrão.')
    if ITALIAN in groups and groups[ITALIAN]['populations']!=LATAM_MEDITERRANEAN_POPULATIONS:
        raise ValueError('A revisão conjunta requer TSI ou a ausência explícita da fonte italiana.')
    if any('Druze.HO' in s['populations'] for s in sources):
        raise ValueError('A revisão conjunta não inclui Druze.')
    variants=[]
    for geography,italian,broad_jewish in product([True,False],[True,False],[True,False]):
        changed=deepcopy(sources)
        if italian and ITALIAN not in groups:
            changed.append(source(ITALIAN,LATAM_MEDITERRANEAN_POPULATIONS,'Europeu'))
        if not italian:
            changed=[s for s in changed if s['label']!=ITALIAN]
        for s in changed:
            if s['label']=='Ibérico' and not geography:
                s['populations']=[p for p in s['populations'] if p not in {'Basque_Spanish.HO','IBS_CanaryIslands.HO'}]
            if s['label']==JEWISH:
                s['populations']=list(JEWISH_POPULATIONS if broad_jewish else MEDITERRANEAN_JEWISH)
        panel.validate_sources(changed)
        variants.append(dict(iberian_pool='Ibérico completo' if geography else 'Ibérico sem bascos/canários',
            italian_included=italian,jewish_pool='Judaico amplo' if broad_jewish else 'Judaico mediterrâneo',sources=changed))
    return variants


def compare_joint(panel, raw, config, filename='raw.txt', progress=None):
    variants=joint_variants(panel,config['sources'])
    ids,_,_=harmonize(panel,raw,filename,config['build'])
    common=np.ones(len(ids),dtype=bool)
    for variant in variants:
        _,covered,_=panel.frequencies(variant['sources'],coverage=config['reference_min_coverage'])
        common&=(covered[ids]>=config['reference_min_coverage']).all(1)
    ids=ids[common]
    if len(ids)<200:raise ValueError('Poucos SNPs comuns para a revisão conjunta.')
    rows=[];analyses=[]
    for i,variant in enumerate(variants):
        if progress:progress(i+1,len(variants))
        r=analyze(panel,raw,variant['sources'],filename=filename,build=config['build'],
            spacing_cm=config['spacing_cm'],generations=config['generations'],
            coverage=config['reference_min_coverage'],marker_ids=ids)
        values={x['source']:x['percent'] for x in r['rows']}
        rows.append(dict(iberian_pool=variant['iberian_pool'],italian_included=variant['italian_included'],
            jewish_pool=variant['jewish_pool'],iberian=values['Ibérico'],italian=values.get(ITALIAN),
            ashkenazi=values['Judeu Ashkenazi'],sephardic_mizrahi=values[JEWISH],
            snps=r['qc']['n_snps']))
        analyses.append(dict(config=r['config'],qc=r['qc'],optimizer=r['optimizer'],rows=r['rows']))
    if len({a['qc']['analyzed_loci_sha256'] for a in analyses})!=1:
        raise RuntimeError('As comparações não usaram os mesmos SNPs.')
    return dict(method='Factorial reference sensitivity on identical loci; not genealogical validation, confidence intervals or automatic model selection',
        raw_sha256=hashlib.sha256(raw).hexdigest(),panel_sha256=panel.manifest['panel_sha256'],
        rows=rows,analyses=analyses)
