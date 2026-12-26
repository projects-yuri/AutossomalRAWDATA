"""Reference profiles, sample selection and within-source weighting.

No function here has access to the target genotype or its fitted proportions.
"""
from copy import copy, deepcopy
import hashlib
import json
import zlib
import numpy as np
import caribe as cb
import turquia_caucaso as tc
from cone_sul import INSULAR_POPULATIONS

PORTUGAL = 'Portugal_GSE129663'
PORTUGAL_TRIAL = 'portugal_only'
REGIONAL_TRIAL = 'iberian_regional'
TRIALS = (REGIONAL_TRIAL, PORTUGAL_TRIAL)
REGIONAL_MAINLAND = ('Spanish_Galicia.HO', 'Spanish_Extremadura.HO', 'Spanish_Andalucia.HO')
EAST_SEPHARDIC = ('Turkish_Jew.HO', 'Sephardic_Bulgaria_GSE21478')
MAGHREB_JEWISH = ('Moroccan_Jew.HO', 'Jew_Moroccan.HO')
# Subsets of the Colonial baseline. Preserve all other populations and
# complementary Amazonian frequencies, without creating synthetic individuals.
TRIAL_SIZES = {
    'Yoruba.HO': 2, 'ESN.HO': 2,
    'Semo2019_Umbundu': 3, 'Semo2019_Nyaneka': 3, 'Semo2019_Ganguela': 3,
    'BantuKenya.HO': 4, 'LWK.HO': 4,
    'Surui.HO': 4, 'Karitiana.HO': 4,
    'Moroccan.HO': 4, 'Turkish_Jew.HO': 4,
    'Sephardic_Bulgaria_GSE21478': 2, 'Moroccan_Jew.HO': 2,
}
SPACING = .005
PROFILES = ('base','peninsular','insular','italy')
ITALY = ('Italian_Piedmont.HO','Italian_Lombardy.HO','Italian_Emilia.HO',
         'Italian_Campania.HO','Italian_Calabria.HO','Sicilian.HO')
ITALIAN_LABEL = 'Península Itálica & Mediterrâneo'
CORE = ('IberiaV66_Spanish','Spanish_Andalucia.HO','Spanish_Galicia.HO',
        'Spanish_Extremadura.HO','Spanish_Castilla_y_Leon.HO')
MAINLAND = CORE+('Spanish_Cantabria.HO','Spanish_Murcia.HO','Spanish_Catalonia.HO',
                  'Spanish_Aragon.HO','Spanish_Valencia.HO','Basque_Spanish.HO','Spanish_Castilla_la_Mancha.HO')
ISLANDS = ('Spanish_Baleares.HO','Spanish_Menorca.HO',*cb.CANARIES)
# A second assay cohort from the same locality must not get a second vote.
SAME_GROUP = {'IberiaV66_'+k:'Spanish_'+k+'.HO' for k in (
    'Galicia','Extremadura','Castilla_y_Leon','Castilla_la_Mancha','Catalonia','Murcia','Valencia')}
SAME_GROUP.update({'IberiaV66_LeonExtra':'Spanish_Castilla_y_Leon.HO',
                   'Mende.DG':'Mende.HO','Jew_Moroccan.HO':'Moroccan_Jew.HO',
                   'LWK.HO':'Luhya.HO'})


def load_sizes(folder,manifest):
    doc=json.loads((folder/'sample_sizes.json').read_text())
    if doc['parent_panel_sha256']!=manifest['panel_sha256'] or doc['inputs']['bed']!=manifest['bed_sha256']:
        raise ValueError('Painel incompatível com os recortes.')
    chunks=[]
    for i,item in enumerate(doc['chunks']):
        filename='sizes_%02d.bin'%i
        block=(folder/filename).read_bytes()
        if item['path']!=filename or hashlib.sha256(block).hexdigest()!=item['sha256']:
            raise ValueError('Recortes de referência alterados.')
        chunks.append(block)
    choices={}
    for row in doc['variants']:
        sizes=choices.setdefault(row['population'],{})
        n=row['n']
        if n in sizes or n<2:raise ValueError('Recorte duplicado ou inválido.')
        i=row['start']
        data=chunks[row['chunk']][i:i+row['length']]
        sizes[n]=(data,row['selected_ids_sha256'])
    return choices


def available_profiles(preset):
    from ancestralidade import BRAZIL_NO_RECENT, BRAZIL_CONTROLLED
    if preset == tc.MODEL:
        return ('base',)
    if preset == BRAZIL_NO_RECENT:
        return ('base', REGIONAL_TRIAL, *PROFILES[1:], PORTUGAL_TRIAL)
    if preset == BRAZIL_CONTROLLED:
        return ('base', REGIONAL_TRIAL, *PROFILES[1:])
    return PROFILES


def regional_trial(panel, preset):
    from ancestralidade import BRAZIL_CONTROLLED, BRAZIL_NO_RECENT, jewish_source
    if preset not in (BRAZIL_NO_RECENT, BRAZIL_CONTROLLED):
        raise ValueError('Perfil incompatível com a região.')
    recipe = deepcopy(panel.models[preset])
    # Keep the national cohort supplemental, never part of a regional rank.
    recipe[0].update(populations=[*REGIONAL_MAINLAND, PORTUGAL],
                     optional_populations=[PORTUGAL])
    jewish = jewish_source(intermediate=True)
    recipe = [jewish if s['label']==jewish['label'] else s for s in recipe]
    sizes = {**TRIAL_SIZES, 'Turkish_Jew.HO': 2}
    if preset == BRAZIL_CONTROLLED:
        sizes['Czech.HO'] = 4
    return recipe, sizes


def portugal_trial(panel):
    from ancestralidade import BRAZIL_NO_RECENT
    recipe = deepcopy(panel.models[BRAZIL_NO_RECENT])
    recipe[0]['populations'] = [PORTUGAL]
    recipe[0].pop('optional_populations', None)
    return recipe, TRIAL_SIZES.copy()


def grouped_populations(source, profile):
    groups={}
    for k in source['populations']:
        group = SAME_GROUP.get(k,k)
        if profile == REGIONAL_TRIAL and k in EAST_SEPHARDIC:
            group = 'Turquia e Bálcãs'
        groups.setdefault(group,[]).append(k)
    return groups


def regional_groups(sources):
    return {ids[0]:set(ids) for s in sources
            for ids in grouped_populations(s,REGIONAL_TRIAL).values()}


def group_plan(panel, source, sizes, weighting, caps, *, profile=None):
    """Per-cohort multipliers. An absent observation always contributes zero."""
    if profile is None:
        profile = getattr(panel, 'reference_options', {}).get('profile')
    groups=grouped_populations(source,profile)
    pops=source['populations']
    totals={g:sum(sizes.get(k,panel.catalog_by_id[k]['n']) for k in members)
            for g,members in groups.items()}
    # The Portuguese trial gives each population in a source the same
    # nominal weight, even alongside a singleton. No individual is upweighted.
    floor = 1 if profile in TRIALS else 2
    limit=max(floor,min(totals.values())) if len(groups)>1 else None
    factors={}
    plan=[]
    for g,members in groups.items():
        n=totals[g]
        default=min(n,limit) if weighting=='balanced' and limit else n
        # Reduce only the Moroccan Jewish contribution within this source.
        # Keep all measured people for the similarity comparison.
        if (profile == REGIONAL_TRIAL and weighting == 'balanced'
                and g == MAGHREB_JEWISH[0] and 'Turquia e Bálcãs' in groups):
            default = min(default, 3)
        amount=caps.get(members[0],default)
        if type(amount) is not int or not 1<=amount<=n:
            raise ValueError('Peso fora da faixa de amostras disponíveis.')
        factors.update({k:amount/n for k in members})
        plan.append(dict(group=g,populations=members,selected=n,automatic=default,weight=amount))
    return np.array([factors[k] for k in pops],dtype=float),plan


def settings(panel,sources,*,sample_sizes=None,weight_caps=None,weighting='balanced',profile='base',regional_preset=None):
    sizes={} if sample_sizes is None else sample_sizes
    caps={} if weight_caps is None else weight_caps
    if weighting not in ('balanced','observed') or profile not in (*PROFILES,*TRIALS,'custom'):
        raise ValueError('Perfil ou balanceamento inválido.')
    if not isinstance(sizes,dict) or not isinstance(caps,dict):
        raise ValueError('Configuração de referências inválida.')
    if profile == PORTUGAL_TRIAL and (sources, sizes) != portugal_trial(panel):
        raise ValueError('Perfil ou balanceamento inválido.')
    if profile == REGIONAL_TRIAL:
        from ancestralidade import BRAZIL_NO_RECENT, BRAZIL_CONTROLLED
        # Pre-1.52 JSON lacks the parent, but the original sources identify it.
        allowed_presets = (BRAZIL_NO_RECENT, BRAZIL_CONTROLLED)
        if regional_preset is None:
            regional_preset = next((name for name in allowed_presets
                                    if sources == regional_trial(panel,name)[0]), None)
        if regional_preset not in allowed_presets:
            raise ValueError('Perfil incompatível com a região.')
    elif regional_preset is not None:
        raise ValueError('Perfil incompatível com a região.')
    members={p for s in sources for p in s['populations']}
    for k,n in sizes.items():
        if k not in members or type(n) is not int or n not in panel.size_options.get(k,{}):
            raise ValueError('Tamanho de amostra indisponível para a população.')
    allowed=set()
    for s in sources:
        _,plan=group_plan(panel,s,sizes,weighting,caps,profile=profile)
        allowed.update(row['populations'][0] for row in plan)
    if caps.keys()-allowed:
        raise ValueError('Peso sem população correspondente.')
    options=dict(sample_sizes=dict(sizes),weight_caps=dict(caps),weighting=weighting,profile=profile)
    if regional_preset is not None:
        options['regional_preset']=regional_preset
    return options


def analysis_panel(panel,sources,**kwargs):
    """A request-local view, leaving the shared catalog and arrays untouched."""
    options=settings(panel,sources,**kwargs)
    view=copy(panel)
    view.reference_options=options
    if not options['sample_sizes']:return view
    view.catalog_by_id=panel.catalog_by_id.copy()
    view.z=panel.z.copy()
    for k in ('called','ac'):
        view.z[k]=panel.z[k].copy()
    for k,n in options['sample_sizes'].items():
        packed,identity=panel.size_options[k][n]
        data=np.frombuffer(zlib.decompress(packed),dtype=np.uint8).reshape(2,len(panel.z['chr']))
        j=panel.index[k]
        called=panel.z['called'][:,j].astype(int)-data[1]
        ac=panel.z['ac'][:,j].astype(int)-data[0]
        old=panel.catalog_by_id[k]
        if (n>=old['n'] or old.get('ploidy',2)!=2 or (data[1]>n).any() or (data[0]>2*data[1]).any()
            or (called<0).any() or (called>old['n']-n).any() or (ac<0).any() or (ac>2*called).any()):
            raise ValueError('Recorte incompatível com a população original.')
        view.z['ac'][:,j],view.z['called'][:,j]=data
        view.catalog_by_id[k]=dict(old,n=n,available_n=old['n'],selected_ids_sha256=identity)
    view.catalog=[view.catalog_by_id[c['id']] for c in panel.catalog]
    return view


def profile_sources(panel,preset,profile):
    """Generate a recipe and real size choices. Source shares are never fixed."""
    if preset not in panel.models or profile not in available_profiles(preset):
        raise ValueError('Perfil incompatível com a região.')
    if profile == PORTUGAL_TRIAL:
        recipe, sizes = portugal_trial(panel)
    elif profile == REGIONAL_TRIAL:
        recipe, sizes = regional_trial(panel,preset)
    else:
        recipe, sizes = deepcopy(panel.models[preset]), {}
    if profile=='base':return recipe,sizes
    def compact(keys):
        for k in keys:
            if 4 in panel.size_options.get(k,{}):
                sizes[k]=4
    if profile in ('peninsular','insular'):
        recipe[0]['populations']=list(MAINLAND if profile=='peninsular' else CORE)
        # Portugal supplements only Brazilian presets. It does not constrain
        # the required array intersection when its chip has no data.
        if PORTUGAL in recipe[0].get('optional_populations', []):
            recipe[0]['populations'].append(PORTUGAL)
        compact(recipe[0]['populations'])
        if profile=='insular':
            recipe[1].update(populations=list(ISLANDS),optional_populations=list(cb.CANARIES))
            compact(cb.CANARIES)
        # Peninsular keeps each model's original island references.
    elif profile=='italy':
        row=next((s for s in recipe if s['label']==ITALIAN_LABEL),None)
        if row is None:
            row=dict(label=ITALIAN_LABEL,section='Europeu')
            recipe.insert(2,row)
        row.update(populations=list(ITALY))
        compact(ITALY)
    panel.validate_sources(recipe)
    settings(panel,recipe,sample_sizes=sizes,profile=profile)
    return recipe,sizes


def match_profile(panel,sources,sizes):
    for name in panel.models:
        for profile in available_profiles(name):
            expected,n=profile_sources(panel,name,profile)
            if sources==expected and sizes==n:return name,profile
    return None,'custom'


def options_for(config,sources=None):
    """Carry settings to fits and sensitivity runs, dropping replaced populations."""
    opts={k:config[k] for k in ('sample_sizes','weight_caps','weighting','profile','regional_preset') if k in config}
    if sources is not None:
        members={p for s in sources for p in s['populations']}
        if opts.get('profile') == PORTUGAL_TRIAL and sources != config['sources']:
            opts['profile'] = 'custom'
            if opts.get('weighting', 'balanced') == 'balanced':
                caps = dict(opts.get('weight_caps', {}))
                for s in sources:
                    if 'Kongo.DG' in s['populations'] and s in config['sources']:
                        for k in s['populations']:
                            caps.setdefault(k, 1)
                opts['weight_caps'] = caps
        if opts.get('profile') == REGIONAL_TRIAL and sources != config['sources']:
            # Preserve manual weights for unchanged groups. An auxiliary panel
            # can replace e.g. the two-cohort Sephardic group with Turkey alone.
            old_groups = regional_groups(config['sources'])
            new_groups = regional_groups(sources)
            opts['weight_caps'] = {k:v for k,v in opts.get('weight_caps',{}).items()
                                   if k in new_groups and old_groups.get(k)==new_groups[k]}
        for k in ('sample_sizes','weight_caps'):
            if k in opts:opts[k]={p:n for p,n in opts[k].items() if p in members}
    return opts


def expanded_available(sources):
    from cone_sul import complete_southern_pool
    return cb.can_expand(sources) or (complete_southern_pool(sources) and not cb.is_caribbean(sources))


def resolve_mode(sources,mode):
    if not expanded_available(sources):
        return cb.resolve_mode(sources,mode)
    if mode is None:return cb.EXPANDED
    if mode not in (cb.EXPANDED,cb.STRICT):raise ValueError(cb.MODE_ERROR)
    return mode
