"""Session-local Bantu reference sensitivity on identical RAW loci, without targets."""
import perfis as pf
from copy import deepcopy
import hashlib
import numpy as np
from ancestralidade import analyze, harmonize, LATAM_EASTERN_BANTU_POPULATIONS as KENYA

MOZAMBIQUE = ['Semo2019_Bitonga', 'Semo2019_Changana', 'Semo2019_Chopi',
    'Semo2019_Makhuwa', 'Semo2019_Manyika', 'Semo2019_Mwani', 'Semo2019_Ndau',
    'Semo2019_Nyanja', 'Semo2019_Ronga', 'Semo2019_Sena', 'Semo2019_Tswa', 'Semo2019_Yao']


def bantu_variants(sources):
    east = next((i for i, s in enumerate(sources) if s['label'] == 'Bantos Orientais'), None)
    west = next((s for s in sources if s['label'] == 'Bantos Ocidentais'), None)
    if east is None or west is None or set(sources[east]['populations']) not in (set(KENYA),set(KENYA + MOZAMBIQUE)):
        raise ValueError('O diagnóstico requer as fontes bantu do modelo América Latina padrão.')
    variants=[]
    for label, pops in [('Quênia + Moçambique', KENYA + MOZAMBIQUE),
                        ('Quênia sem Moçambique', KENYA), ('Moçambique sem Quênia', MOZAMBIQUE)]:
        changed=deepcopy(sources)
        changed[east]['populations']=pops.copy()
        variants.append((label,changed))
    return variants


def compare_bantu(panel, raw, config, filename='raw.txt', progress=None):
    variants=bantu_variants(config['sources'])
    ids,_,_=harmonize(panel,raw,filename,config['build'])
    common=np.ones(len(ids),dtype=bool)
    for _,sources in variants:
        _,coverage,_=pf.analysis_panel(panel,sources,**pf.options_for(config,sources)).frequencies(sources,coverage=config['reference_min_coverage'])
        common &= (coverage[ids] >= config['reference_min_coverage']).all(1)
    common_ids=ids[common]
    if len(common_ids)<200:
        raise ValueError('Poucos SNPs comuns para comparar as referências bantu.')
    rows=[]
    results=[]
    for label,sources in variants:
        if progress:
            progress(label)
        r=analyze(panel,raw,sources,filename=filename,build=config['build'],
            spacing_cm=config['spacing_cm'],generations=config['generations'],
            coverage=config['reference_min_coverage'],marker_ids=common_ids,**pf.options_for(config,sources))
        values={row['source']:row['percent'] for row in r['rows']}
        west=values['Bantos Ocidentais']; east=values['Bantos Orientais']
        rows.append(dict(variant=label,western_bantu=west,eastern_bantu=east,
            bantu_total=west+east,ssa_total=sum(row['percent'] for row in r['rows'] if row['section']=='Subsaariano'),
            snps=r['qc']['n_snps']))
        results.append(dict(variant=label,config=r['config'],rows=r['rows'],qc=r['qc'],optimizer=r['optimizer']))
    # Both coverage and thinning must yield exactly the same SNP count.
    if len({r['snps'] for r in rows})!=1 or len({r['qc']['analyzed_loci_sha256'] for r in results})!=1:
        raise RuntimeError('As comparações não usaram os mesmos SNPs.')
    return dict(method='Sensitivity to East Bantu references, on identical harmonized loci; not confidence intervals or external validation',
        raw_sha256=hashlib.sha256(raw).hexdigest(),reference_loci_sha256=hashlib.sha256(np.sort(common_ids).astype('<i8').tobytes()).hexdigest(),
        panel_sha256=panel.manifest['panel_sha256'],rows=rows,analyses=results)


def jewish_variants(sources, *, profile=None):
    """Compare Jewish pools and an Ashkenazi omission control, without Druze."""
    from ancestralidade import (SEPHARDIC_MENA_EUROPE_POPULATIONS as JEWISH_POPULATIONS,
        SEPHARDIC_RECENT_POPULATIONS,SEPHARDIC_INTERMEDIATE_POPULATIONS,jewish_source)
    label='Judeu Sefardita — MENA & Europa'
    jewish=next((s for s in sources if s['label']==label),None)
    ash=next((s for s in sources if s['label']=='Judeu Ashkenazi'),None)
    if (jewish is None or ash is None or set(ash['populations'])!={'Jew_Ashkenazi.HO'}
            or set(jewish['populations']) not in (set(JEWISH_POPULATIONS),set(JEWISH_POPULATIONS)|{'Druze.HO'},set(SEPHARDIC_RECENT_POPULATIONS),set(SEPHARDIC_RECENT_POPULATIONS)|{'Druze.HO'},set(SEPHARDIC_INTERMEDIATE_POPULATIONS))):
        raise ValueError('O diagnóstico requer as referências judaicas padrão de América Latina.')
    clean=deepcopy(sources)
    for s in clean:
        s['populations']=[p for p in s['populations'] if p!='Druze.HO']
        if 'optional_populations' in s:
            s['optional_populations']=[p for p in s['optional_populations'] if p!='Druze.HO']
    clean=[s for s in clean if s['populations']]
    recent=set(jewish['populations'])-{'Druze.HO'}==set(SEPHARDIC_RECENT_POPULATIONS)
    intermediate=set(jewish['populations'])==set(SEPHARDIC_INTERMEDIATE_POPULATIONS)
    clean=[jewish_source(recent=recent,intermediate=intermediate) if s['label']==label else s for s in clean]
    mediterranean=[jewish_source(recent=not recent and not intermediate) if s['label']==label else deepcopy(s) for s in clean]
    without_ash=[deepcopy(s) for s in clean if s['label']!='Judeu Ashkenazi']
    variants=[('Padrão sem Druze',clean),('Referência judaica ampla' if recent or intermediate else 'Referência judaica mediterrânea',mediterranean),('Sem referência Ashkenazi',without_ash)]
    if intermediate:
        reduced = 'Núcleo sefardita reduzido' if profile == pf.PORTUGAL_TRIAL else 'Núcleo sefardita reduzido (14)'
        variants.append((reduced,[jewish_source(recent=True) if s['label']==label else deepcopy(s) for s in clean]))
    return variants


def compare_jewish(panel, raw, config, filename='raw.txt', progress=None):
    variants=jewish_variants(config['sources'],profile=config.get('profile'))
    ids,_,_=harmonize(panel,raw,filename,config['build'])
    common=np.ones(len(ids),dtype=bool)
    for _,sources in variants:
        _,coverage,_=pf.analysis_panel(panel,sources,**pf.options_for(config,sources)).frequencies(sources,coverage=config['reference_min_coverage'])
        common &= (coverage[ids]>=config['reference_min_coverage']).all(1)
    common_ids=ids[common]
    if len(common_ids)<200:
        raise ValueError('Poucos SNPs comuns para comparar as referências judaicas.')
    rows=[];analyses=[]
    for label,sources in variants:
        if progress:progress(label)
        result=analyze(panel,raw,sources,filename=filename,build=config['build'],
            spacing_cm=config['spacing_cm'],generations=config['generations'],
            coverage=config['reference_min_coverage'],marker_ids=common_ids,**pf.options_for(config,sources))
        values={r['source']:r['percent'] for r in result['rows']}
        a=values.get('Judeu Ashkenazi');s=values['Judeu Sefardita — MENA & Europa']
        rows.append(dict(variant=label,ashkenazi=a,sephardic_mizrahi=s,jewish_total=(a or 0)+s,snps=result['qc']['n_snps'],
            log_likelihood=result['optimizer']['log_likelihood']))
        analyses.append(dict(variant=label,config=result['config'],rows=result['rows'],
                             qc=result['qc'],optimizer=result['optimizer']))
    if len({a['qc']['analyzed_loci_sha256'] for a in analyses})!=1:
        raise RuntimeError('As comparações não usaram os mesmos SNPs.')
    return dict(method='Reference sensitivity on identical RAW loci; not a genealogical test, confidence interval, or calibrated Jewish ancestry probability',
        raw_sha256=hashlib.sha256(raw).hexdigest(),panel_sha256=panel.manifest['panel_sha256'],
        rows=rows,analyses=analyses,
        sensitivity_range={key:[min(r[key] for r in rows if r['ashkenazi'] is not None),
                               max(r[key] for r in rows if r['ashkenazi'] is not None)]
                           for key in ('ashkenazi','sephardic_mizrahi','jewish_total')},
        ashkenazi_redistribution=ashkenazi_redistribution(analyses[0]['rows'],analyses[2]['rows']),
        ashkenazi_fit_control=dict(log_likelihood_gain=rows[0]['log_likelihood']-rows[2]['log_likelihood'],
            interpretation='Nested-model fit comparison, not genealogical confirmation or an ancestry percentage'))


def ashkenazi_redistribution(with_ash, without_ash):
    """Signed weight shifts after omission; descriptive, never reassign ancestry."""
    before={r['source']:r['percent'] for r in with_ash}
    after={r['source']:r['percent'] for r in without_ash}
    return dict(removed_weight=before.get('Judeu Ashkenazi',0),
        shifts=[dict(source=label,percentage_points=after.get(label,0)-before.get(label,0))
            for label in before if label!='Judeu Ashkenazi'],
        interpretation='Refitting without Ashkenazi shows reference competition, not the true destination of ancestry. No weights are transferred to the main report.')


def senegambia_variants(sources):
    """Reference omission and added Mende control; no regional weight caps."""
    from ancestralidade import SENEGAMBIA_LABEL, MANDENKA_SUBSET, MAX_SOURCES
    selected=next((s for s in sources if s['label']==SENEGAMBIA_LABEL),None)
    if selected is None or selected['populations'] not in (['Mandenka.HO'],[MANDENKA_SUBSET]):
        raise ValueError('O diagnóstico requer a fonte Mandenka padrão.')
    mende_ids={'Mende.HO','Mende.DG'}
    if len(sources)>=MAX_SOURCES or any(mende_ids.intersection(s['populations']) for s in sources if s['label']!='Golfo da Guiné'):
        raise ValueError('O controle Mende requer espaço para uma fonte adicional e referências Mende apenas no Golfo da Guiné ou ausentes.')
    if any(set(s['populations'])<=mende_ids for s in sources if s['label']=='Golfo da Guiné'):
        raise ValueError('O Golfo da Guiné precisa de referências adicionais além de Mende.')
    clean=deepcopy(sources)
    without=[deepcopy(s) for s in clean if s['label']!=SENEGAMBIA_LABEL]
    with_mende=deepcopy(clean)
    moved=[]
    for src in with_mende:
        if src['label']=='Golfo da Guiné':
            moved=[p for p in src['populations'] if p in mende_ids]
            src['populations']=[p for p in src['populations'] if p not in mende_ids]
            if 'optional_populations' in src:
                src['optional_populations']=[p for p in src['optional_populations'] if p not in mende_ids]
                if not src['optional_populations']:src.pop('optional_populations')
    with_mende.append(dict(label='Mende — controle experimental',populations=moved or ['Mende.HO'],section='Subsaariano'))
    complete=deepcopy(clean)
    next(s for s in complete if s['label']==SENEGAMBIA_LABEL)['populations']=['Mandenka.HO']
    return [('Referências atuais',clean),('Sem referência Mandenka',without),('Com controle Mende',with_mende),('Mandenka — coorte completa (17)',complete)]


def compare_senegambia(panel, raw, config, filename='raw.txt'):
    from ancestralidade import SENEGAMBIA_LABEL
    variants=senegambia_variants(config['sources'])
    ids,_,_=harmonize(panel,raw,filename,config['build'])
    common=np.ones(len(ids),dtype=bool)
    for _,sources in variants:
        _,cov,_=pf.analysis_panel(panel,sources,**pf.options_for(config,sources)).frequencies(sources,coverage=config['reference_min_coverage'])
        common&=(cov[ids]>=config['reference_min_coverage']).all(1)
    common_ids=ids[common]
    if len(common_ids)<200:raise ValueError('Poucos SNPs comuns para comparar Senegâmbia.')
    rows=[];analyses=[]
    for label,sources in variants:
        result=analyze(panel,raw,sources,filename=filename,build=config['build'],
            spacing_cm=config['spacing_cm'],generations=config['generations'],
            coverage=config['reference_min_coverage'],marker_ids=common_ids,**pf.options_for(config,sources))
        values={r['source']:r['percent'] for r in result['rows']}
        rows.append(dict(variant=label,senegambia=values.get(SENEGAMBIA_LABEL),
            gulf_of_guinea=values.get('Golfo da Guiné',0),western_bantu=values.get('Bantos Ocidentais',0),
            mende=values.get('Mende — controle experimental'),
            ssa_total=sum(r['percent'] for r in result['rows'] if r['section']=='Subsaariano'),snps=result['qc']['n_snps']))
        analyses.append(dict(variant=label,config=result['config'],rows=result['rows'],qc=result['qc'],optimizer=result['optimizer']))
    if len({r['qc']['analyzed_loci_sha256'] for r in analyses})!=1:
        raise RuntimeError('As comparações não usaram os mesmos SNPs.')
    return dict(method='Same-locus reference sensitivity; Mende is a small experimental cohort, not a validated regional ancestry estimate. No coefficients are capped or transferred.',
        raw_sha256=hashlib.sha256(raw).hexdigest(),panel_sha256=panel.manifest['panel_sha256'],rows=rows,analyses=analyses,
        reference_loci_sha256=hashlib.sha256(np.sort(common_ids).astype('<i8').tobytes()).hexdigest())


def portugal_variants(panel, config):
    """First change the mainland alone, then restore the other colonial sources."""
    from ancestralidade import BRAZIL_NO_RECENT
    if (config.get('profile') != pf.PORTUGAL_TRIAL
            or (config['sources'], config['sample_sizes']) != pf.portugal_trial(panel)):
        raise ValueError('Perfil ou balanceamento inválido.')
    trial = config['sources']
    baseline = panel.models[BRAZIL_NO_RECENT]
    mixed = [deepcopy(baseline[0]), *deepcopy(trial[1:])]
    mixed_options = pf.options_for(config, mixed)
    mixed_options.setdefault('weight_caps', {}).pop(pf.PORTUGAL, None)
    return [('portugal', trial, pf.options_for(config)),
            ('mixed', mixed, mixed_options), ('baseline', baseline, {})]


def compare_portugal(panel, raw, config, filename='raw.txt', progress=None):
    """Intersect before thinning and require identical fitted SNP IDs across fits."""
    from nomes import TRIAL_SHORT
    variants = portugal_variants(panel, config)
    ids, _, _ = harmonize(panel, raw, filename, config['build'])
    threshold = config['reference_min_coverage']
    for _, sources, options in variants:
        view = pf.analysis_panel(panel, sources, **options)
        _, coverage, _ = view.frequencies(sources, coverage=threshold)
        ids = ids[(coverage[ids] >= threshold).all(axis=1)]
    if len(ids) < 200:
        raise ValueError(TRIAL_SHORT)
    estimates = {}
    loci = set()
    for key, sources, options in variants:
        if progress:
            progress(key)
        fit = analyze(panel, raw, sources, filename=filename, build=config['build'],
                      spacing_cm=config['spacing_cm'], generations=config['generations'],
                      coverage=threshold, marker_ids=ids, **options)
        qc = fit['qc']
        loci.add((qc['n_snps'], qc['analyzed_loci_sha256']))
        estimates[key] = {row['source']: row['percent'] for row in fit['rows']}
    if len(loci) != 1:
        raise RuntimeError('As comparações não usaram os mesmos SNPs.')
    n, digest = loci.pop()
    return dict(n_snps=n, analyzed_loci_sha256=digest, rows=[
        dict(source=source, **{key: values[source] for key, values in estimates.items()})
        for source in estimates['portugal']])
