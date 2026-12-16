"""Session-local Bantu reference sensitivity on identical RAW loci, without targets."""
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
        _,coverage,_=panel.frequencies(sources,coverage=config['reference_min_coverage'])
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
            coverage=config['reference_min_coverage'],marker_ids=common_ids)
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


def jewish_variants(sources):
    """Separate reference identity from shared Levantine affinity; no target %s."""
    from ancestralidade import JEWISH_POPULATIONS, levantine_comparison_source
    label='Judeu Sefardita/Mizharim'
    jewish=next((s for s in sources if s['label']==label),None)
    ash=next((s for s in sources if s['label']=='Judeu Ashkenazi'),None)
    if (jewish is None or ash is None or set(ash['populations'])!={'Jew_Ashkenazi.HO'}
            or set(jewish['populations']) not in (set(JEWISH_POPULATIONS),set(JEWISH_POPULATIONS)|{'Druze.HO'})):
        raise ValueError('O diagnóstico requer as referências judaicas padrão de América Latina.')
    neutral=[s for s in sources if 'Druze.HO' in s['populations'] and s is not jewish]
    if any(s['label']!='Levante — proxy druso' or s['populations']!=['Druze.HO'] for s in neutral):
        raise ValueError('O diagnóstico requer a comparação levantina padrão separada.')
    clean=[deepcopy(s) for s in sources if s not in neutral]
    if len(clean)>=16:
        raise ValueError('Remova uma fonte antes de executar a comparação judaica.')
    next(s for s in clean if s['label']==label)['populations']=JEWISH_POPULATIONS.copy()
    historical=deepcopy(clean)
    next(s for s in historical if s['label']==label)['populations'].append('Druze.HO')
    reviewed=deepcopy(clean)+[levantine_comparison_source()]
    return [('Pool histórico com Druze',historical),
            ('Somente referências judaicas',clean),
            ('Judaicas e comparação levantina',reviewed)]


def compare_jewish(panel, raw, config, filename='raw.txt', progress=None):
    variants=jewish_variants(config['sources'])
    ids,_,_=harmonize(panel,raw,filename,config['build'])
    common=np.ones(len(ids),dtype=bool)
    for _,sources in variants:
        _,coverage,_=panel.frequencies(sources,coverage=config['reference_min_coverage'])
        common &= (coverage[ids]>=config['reference_min_coverage']).all(1)
    common_ids=ids[common]
    if len(common_ids)<200:
        raise ValueError('Poucos SNPs comuns para comparar as referências judaicas.')
    rows=[];analyses=[]
    for label,sources in variants:
        if progress:progress(label)
        result=analyze(panel,raw,sources,filename=filename,build=config['build'],
            spacing_cm=config['spacing_cm'],generations=config['generations'],
            coverage=config['reference_min_coverage'],marker_ids=common_ids)
        values={r['source']:r['percent'] for r in result['rows']}
        a=values['Judeu Ashkenazi'];s=values['Judeu Sefardita/Mizharim']
        rows.append(dict(variant=label,ashkenazi=a,sephardic_mizrahi=s,jewish_total=a+s,
            levantine=values.get('Levante — proxy druso',0.),snps=result['qc']['n_snps'],
            log_likelihood=result['optimizer']['log_likelihood']))
        analyses.append(dict(variant=label,config=result['config'],rows=result['rows'],
                             qc=result['qc'],optimizer=result['optimizer']))
    if len({a['qc']['analyzed_loci_sha256'] for a in analyses})!=1:
        raise RuntimeError('As comparações não usaram os mesmos SNPs.')
    return dict(method='Reference sensitivity on identical RAW loci; not a genealogical test, confidence interval, or calibrated Jewish ancestry probability',
        raw_sha256=hashlib.sha256(raw).hexdigest(),panel_sha256=panel.manifest['panel_sha256'],
        rows=rows,analyses=analyses,
        sensitivity_range={key:[min(r[key] for r in rows),max(r[key] for r in rows)]
                           for key in ('ashkenazi','sephardic_mizrahi','jewish_total')})
