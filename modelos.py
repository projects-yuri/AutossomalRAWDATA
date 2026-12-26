"""Model editing and validation shared by the Streamlit UI and its tests."""
from copy import deepcopy
import json
import caribe as cb
import perfis as pf
from ancestralidade import SECTIONS, VERSION, MAX_SOURCES, european_sources


def configure_population(panel, sources, population, action='replace', target=0):
    if population not in panel.catalog_by_id:
        raise ValueError('Escolha uma população do catálogo.')
    sources=deepcopy(sources)
    info=panel.catalog_by_id[population]
    if action=='replace':
        if not isinstance(target,int) or not 0<=target<len(sources):
            raise ValueError('Escolha uma fonte para substituir.')
        sources[target].update(label=info['label'],section=info['region'],populations=[population])
        sources[target].pop('optional_populations',None)
        sources[target].pop('frequency_supplements',None)
        for i,s in enumerate(sources):
            if i!=target:
                if population in s['populations']:
                    s.pop('optional_populations',None)
                s['populations']=[p for p in s['populations'] if p!=population]
    elif action=='add':
        for s in sources:
            if population in s['populations']:
                s.pop('optional_populations',None)
            s['populations']=[p for p in s['populations'] if p!=population]
        sources=[s for s in sources if s['populations']]
        if len(sources)>=MAX_SOURCES:
            raise ValueError('Use no máximo 17 fontes. Remova uma antes de adicionar.')
        label=info['label']
        existing={s['label'] for s in sources}
        suffix=2
        while label in existing:
            label=f"{info['label']} ({suffix})";suffix+=1
        sources.append(dict(label=label,section=info['region'],populations=[population]))
    else:
        raise ValueError('Ação inválida.')
    from ancestralidade import NATIVE_AMERICAN_POPULATIONS
    for s in sources:
        if not set(s['populations'])<=set(NATIVE_AMERICAN_POPULATIONS):
            s.pop('frequency_supplements',None)
    return [s for s in sources if s['populations']]


def validate_config(panel, payload):
    if not isinstance(payload,dict) or not isinstance(payload.get('sources'),list):
        raise ValueError('O JSON precisa conter uma lista de fontes em sources.')
    sources=deepcopy(payload['sources'])
    # Retain only supported fields; do not import arbitrary app state.
    clean=[dict(label=str(s['label']).strip(),section=s['section'],populations=list(s['populations']),
        **({'optional_populations':s['optional_populations']} if 'optional_populations' in s else {}),
        **({'frequency_supplements':s['frequency_supplements']} if 'frequency_supplements' in s else {})) for s in sources]
    if not (payload.get('profile') == 'custom' and payload.get('version') in ('1.48.0', '1.48.1')):
        clean=refresh_latam_sources(panel,clean,previous_version=payload.get('version'))
    panel.validate_sources(clean)
    build=str(payload.get('build','37'))
    if build!='37':
        raise ValueError('Este painel usa apenas build 37.')
    spacing=float(payload.get('spacing_cm',pf.SPACING))
    generations=float(payload.get('generations',8))
    coverage=float(payload.get('reference_min_coverage',.8))
    if not .005<=spacing<=.1 or not 1<=generations<=30 or not generations.is_integer() or not .5<=coverage<=1:
        raise ValueError('Os parâmetros do modelo estão fora dos limites permitidos.')
    mode=pf.resolve_mode(clean,payload.get('snp_mode'))
    opts=pf.settings(panel,clean,**pf.options_for(payload))
    return dict(version=VERSION,sources=clean,build=build,spacing_cm=spacing,
                generations=int(generations),reference_min_coverage=coverage,
                **opts,**({'snp_mode':mode} if pf.expanded_available(clean) else {}))


def config_bytes(config):
    return json.dumps(config,ensure_ascii=False,indent=2).encode('utf-8')


def _refresh_legacy_latam_sources(panel, sources):
    """Upgrade known preset pools; preserve custom selections and reject collisions."""
    from ancestralidade import jewish_source, ashkenazi_source, JEWISH_POPULATIONS, SEPHARDIC_BALKAN_LABEL, BRAZIL_RECENT, SEPHARDIC_MENA_EUROPE_LABEL, LATAM_IBERIAN_ADDITIONS, SEPHARDIC_MENA_EUROPE_POPULATIONS, regional_iberian_sources, IBERIAN_REGIONAL_ALIASES, IBERIAN_PENINSULAR_LABEL, source
    cleaned=deepcopy(sources)
    # Explicitly remove Druze from active configurations, including old saved
    # separate controls. Other custom reference selections remain untouched.
    for src in cleaned:
        src['populations']=[p for p in src['populations'] if p!='Druze.HO']
        if 'optional_populations' in src:
            src['optional_populations']=[p for p in src['optional_populations'] if p!='Druze.HO']
    cleaned=[src for src in cleaned if src['populations']]
    for src in cleaned:
        src['label']=IBERIAN_REGIONAL_ALIASES.get(src['label'],src['label'])
        if src['label'] in ('Ibérico','Ibéria','Península Ibérica','Ibéricos Peninsulares — Portugal & Espanha'):
            src['label']=IBERIAN_PENINSULAR_LABEL
        if src['label']=='Broadly European':
            src['label']='Outros Europeus — Norte/Central'
        if src['label']=='Costa da Mina':
            src['label']='Golfo da Guiné'
    # Controlled subsets are intentional selections, not legacy broad-European
    # pools. Preserve their complete configuration (including manual edits).
    from ancestralidade import CONTROLLED_GERMAN_POPULATION, RESTRICTED_IMMIGRANT_POPULATIONS
    review_italian_choices = [
        {'Tuscany_TSI.DG', 'Italian_Emilia.HO'},
        {'Tuscany_Controlled8.DG', 'Italian_Emilia.HO'},
    ]
    full_iberian_review=set(european_sources(panel.catalog)[0]['populations'])|set(LATAM_IBERIAN_ADDITIONS)
    has_full_iberian=any(s['label']==IBERIAN_PENINSULAR_LABEL and set(s['populations'])==full_iberian_review for s in cleaned)
    restricted_review=has_full_iberian and any(s['label']=='Península Itálica & Mediterrâneo' and
        set(s['populations'])=={'Italian_Lombardy.HO','Italian_Campania.HO'} for s in cleaned)
    restricted_ids={pop for pops in RESTRICTED_IMMIGRANT_POPULATIONS.values() for pop in pops
        if pop not in (CONTROLLED_GERMAN_POPULATION,'Polish.DG')}
    if any(restricted_ids.intersection(src['populations']) or CONTROLLED_GERMAN_POPULATION in src['populations'] or
           (src['label']=='Península Itálica & Mediterrâneo' and
            set(src['populations']) in review_italian_choices) for src in cleaned) or restricted_review:
        return cleaned
    # Collapse only recognized, unchanged regional preset cohorts. Custom
    # population choices are preserved. Canary cohorts are retired from this
    # preset, never renamed as Azorean/Madeiran references.
    regional=regional_iberian_sources(panel.catalog)
    known={s['label']:s for s in regional}
    present={s['label']:s for s in cleaned if s['label'] in known}
    if (set(known)<=set(present) and all(present[k]==known[k] for k in known)
            and not any(s['label']==IBERIAN_PENINSULAR_LABEL for s in cleaned)):
        full=source(IBERIAN_PENINSULAR_LABEL,european_sources(panel.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS,'Europeu')
        first=next(i for i,s in enumerate(cleaned) if s['label'] in known)
        cleaned=[s for s in cleaned if s['label'] not in known]
        cleaned.insert(first,full)
    defaults={s['label']:s for s in panel.models[BRAZIL_RECENT]}
    defaults['Península Ibérica']=defaults[IBERIAN_PENINSULAR_LABEL]
    defaults[SEPHARDIC_BALKAN_LABEL]=defaults[SEPHARDIC_MENA_EUROPE_LABEL]
    full_iberian=set(european_sources(panel.catalog)[0]['populations'])|set(LATAM_IBERIAN_ADDITIONS)
    legacy=any(s['label'] in ('Judeu Sefardita/Mizharim',SEPHARDIC_BALKAN_LABEL,'Judeu sefardita — proxy judaico amplo','Ibérico','Ibérico — Peninsular','Outros Europeus — Norte/Central') for s in sources)
    from diagnosticos import KENYA, MOZAMBIQUE
    for src in cleaned:
        if src['label']=='Bantos Orientais' and set(src['populations'])==set(KENYA+MOZAMBIQUE):
            src['populations']=KENYA.copy()
    mainland=set(european_sources(panel.catalog)[0]['populations'])
    broad95={'English_Cornwall.HO','English_Kent.HO','French.HO',
             'French_Brittany.HO','Orcadian.HO','Norwegian.HO','Icelandic.HO'}
    english66={'English_Cornwall.HO','English_Kent.HO','EnglishV66_English',
               'EnglishV66_Cornwall','EnglishV66_Kent','EnglishV66_Cornwall_Devon'}
    broad_label='Alemanha & Europa Central'
    med_label='Península Itálica & Mediterrâneo'
    broad_labels={'Outros Europeus — Norte/Central',broad_label}
    pan={p['id'] for p in panel.catalog if p['region']=='Europeu' and not p.get('subset_of')
        and p['id'] != pf.PORTUGAL
        and not p['id'].startswith(('Spanish_','Canary2018_','IberiaV66_','English_','EnglishV66_'))
        and p['id'] not in ['Basque_Spanish.HO','Basque.HO','IBS_CanaryIslands.HO','Jew_Ashkenazi.HO']}
    latin=any(s['label'] in broad_labels for s in cleaned)
    regional_iberian={p for p in full_iberian if p.startswith(('Spanish_Baleares','Spanish_Eivissa','Spanish_Mallorca','Spanish_Menorca'))}
    previous_191=full_iberian-regional_iberian
    previous_iberian=previous_191-{'IberiaV66_Castilla_la_Mancha','IberiaV66_Catalonia','IberiaV66_Murcia','IberiaV66_Valencia'}
    ib=[s for s in cleaned if s['label'] in (IBERIAN_PENINSULAR_LABEL,'Península Ibérica','Ibérico — Peninsular')
        and set(s['populations']) in (mainland,previous_iberian,previous_191,full_iberian,set(defaults['Península Ibérica']['populations']),
            full_iberian|{'IBS_CanaryIslands.HO'},
            previous_191|{'IBS_CanaryIslands.HO'},previous_iberian|{'IBS_CanaryIslands.HO'})]
    broad=[s for s in cleaned if s['label'] in broad_labels
        and set(s['populations']) in (pan,pan-{'German_GSE73996'},pan-{'Tuscany_TSI.DG'},
            pan-{'German_GSE73996','Tuscany_TSI.DG'},broad95,english66,set(defaults[broad_label]['populations']))]
    if latin and not (ib and broad):
        return cleaned
    old_jew={'Jew_Ashkenazi.HO','Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO'}
    old_med={'Greek.HO','Greek_Central_Macedonia.HO','Greek_WGA.HO','Italian_North.HO','Italian_Calabria.HO','Sicilian.HO'}
    updated=[]
    split_jew=False
    for src in cleaned:
        pops=set(src['populations'])
        if not latin and src in ib and pops==full_iberian:
            updated.append(source(IBERIAN_PENINSULAR_LABEL,european_sources(panel.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS,'Europeu'))
            continue
        if latin and src in ib:
            src=deepcopy(defaults['Península Ibérica'])
        elif latin and src in broad:
            src=deepcopy(defaults[broad_label])
        elif latin and src['label']=='Ibérico — Atlântico' and all(
                p.startswith('Canary2018_') or p=='IBS_CanaryIslands.HO' for p in pops):
            continue
        elif latin and src['label'] in ('Mediterrâneo',med_label) and pops in (
                old_med,{'Italian_North.HO','Italian_Calabria.HO','Sicilian.HO'},
                {'Italian_North.HO','Italian_Campania.HO'},
                {'Italian_Calabria.HO','Sicilian.HO'},{'Tuscany_TSI.DG'},
                {'Italian_North.HO','Italian_North_Additional.DG'},set(defaults[med_label]['populations'])):
            src=deepcopy(defaults[med_label])
        elif latin and src['label']=='Golfo da Guiné' and pops=={'Yoruba.HO','Igbo.DG'}:
            src=deepcopy(defaults['Golfo da Guiné'])
        elif latin and src['label']=='Bantos Ocidentais' and pops=={'Kongo.DG','Semo2019_Umbundu'}:
            src=deepcopy(defaults['Bantos Ocidentais'])
        elif latin and src['label']==SEPHARDIC_MENA_EUROPE_LABEL and pops==set(SEPHARDIC_MENA_EUROPE_POPULATIONS):
            src=jewish_source(recent=True)
        elif src['label']==SEPHARDIC_BALKAN_LABEL and pops=={'Sephardic_Bulgaria_GSE21478'}:
            src=jewish_source(recent=latin)
        elif src['label']=='Judeu Sefardita/Mizharim' and pops in (set(JEWISH_POPULATIONS),set(JEWISH_POPULATIONS)-{'Iraqi_Jew.HO','Jew_Libyan.HO','Jew_Moroccan.HO','Jew_Iraqi.DG'}):
            src=jewish_source(recent=latin)
        elif src['label']=='Judeu Sefardita/Mizharim' and pops==set(JEWISH_POPULATIONS)-{'Iraqi_Jew.HO','Jew_Libyan.HO','Jew_Moroccan.HO','Jew_Iraqi.DG'}:
            src=jewish_source()
        elif src['label']=='Judeu sefardita — proxy judaico amplo' and pops in (
                old_jew,old_jew|{'Moroccan_Jew.HO','Tunisian_Jew.HO'}):
            src=deepcopy(defaults[SEPHARDIC_BALKAN_LABEL]) if latin else jewish_source()
            split_jew=True
        updated.append(src)
    if split_jew:
        if not any(s['label']=='Judeu Ashkenazi' for s in updated):
            updated.append(ashkenazi_source())
    if latin and legacy and not any(s['label'] in ('Mediterrâneo',med_label) for s in updated):
        updated.append(deepcopy(defaults[med_label]))
    if latin and legacy and not any(s['label']=='Povos Eslavos & Polacos' for s in updated):
        updated.append(deepcopy(defaults['Povos Eslavos & Polacos']))
    if latin and all(s['label'] in defaults for s in updated):
        order={label:i for i,label in enumerate(defaults)}
        updated.sort(key=lambda s:order[s['label']])
    try:
        panel.validate_sources(updated)
    except ValueError:
        return cleaned
    return updated


def _upgrade_france_presets(panel,sources,previous_version):
    from ancestralidade import BRAZIL_RECENT,BRAZIL_CONTROLLED,FRENCH_LABEL
    if previous_version==VERSION or any(s['label']==FRENCH_LABEL for s in sources):
        return sources
    path=panel.folder/'modelo_v1252_historico.json'
    if not path.exists():return sources
    previous=json.loads(path.read_text())['models']
    signature=lambda items:{s['label']:s for s in items}
    for name in [BRAZIL_RECENT,BRAZIL_CONTROLLED]:
        current_without_france=[s for s in panel.models[name] if s['label']!=FRENCH_LABEL]
        if signature(sources) in [signature(previous[name]),signature(current_without_france)]:
            return deepcopy(panel.models[name])
    return sources


def _brazil_reference_candidate(sources):
    """Return a candidate preset upgrade; never mutate custom input."""
    from ancestralidade import (NATIVE_AMERICAN_POPULATIONS,
        CENTRAL_HUNTER_POPULATIONS,SOUTHERN_HUNTER_POPULATIONS)
    legacy = {
        'Indígenas Americanos': (
            [{'Surui.HO','Pima.HO','Mixtec.HO'},
             {'Surui.HO','Karitiana.HO','Pima.HO','Mixtec.HO'}],
            NATIVE_AMERICAN_POPULATIONS),
        'Caçadores-coletores da África Central': (
            [{'Biaka.HO','Mbuti.HO'}],CENTRAL_HUNTER_POPULATIONS),
        'Caçadores-coletores da África Austral': (
            [{'Khomani.HO','Ju_hoan_North.HO'}],SOUTHERN_HUNTER_POPULATIONS),
    }
    updated=deepcopy(sources)
    for src in updated:
        rule=legacy.get(src['label'])
        if rule and set(src['populations']) in rule[0] and not src.get('optional_populations'):
            src['populations']=rule[1].copy()
    from amazon_frequencies import DEFAULT_AMAZON_FREQUENCIES
    for src in updated:
        if src['label']=='Indígenas Americanos' and src['populations']==NATIVE_AMERICAN_POPULATIONS and 'frequency_supplements' not in src:
            src['frequency_supplements']=DEFAULT_AMAZON_FREQUENCIES.copy()
    return updated


def _refresh_previous_sources(panel, sources, previous_version=None):
    """Upgrade recognized preset native pools; preserve custom population edits."""
    from ancestralidade import (NATIVE_AMERICAN_POPULATIONS, SENEGAMBIA_LABEL,
        SENEGAMBIA_POPULATIONS, IBERIAN_PENINSULAR_LABEL, source)
    from ancestralidade import BRAZIL_NATIVE_JEWISH_CONTROLLED
    signature=lambda items:{s['label']:s for s in items}
    # v1.32.0 onward: presentation and post-fit comparisons only.
    if previous_version in ("1.32.0", "1.33.0", "1.33.1", "1.33.2"):
        return deepcopy(sources)
    # The interface 2.1 recipes were unchanged from scientific v1.29.0.
    # Upgrade only exact former defaults; current-version custom configs
    # and deliberate custom reference choices remain available.
    for filename in ('modelo_v1310_historico.json','modelo_v1301_historico.json'):
        prior=panel.folder/filename
        if previous_version!=VERSION and prior.exists():
            for name,recipe in json.loads(prior.read_text())['models'].items():
                if signature(sources)==signature(recipe):
                    return deepcopy(panel.models[name])
    old_sixth=panel.folder/'modelo_v1280_historico.json'
    if previous_version=='1.28.0' and old_sixth.exists():
        old=json.loads(old_sixth.read_text())['models'][BRAZIL_NATIVE_JEWISH_CONTROLLED]
        if {s['label']:s for s in sources}=={s['label']:s for s in old}:
            sources=deepcopy(panel.models[BRAZIL_NATIVE_JEWISH_CONTROLLED])
    # Upgrade only the exact former fifth preset. Manual population edits stay.
    from ancestralidade import BRAZIL_RESTRICTED
    old_restricted=panel.folder/'modelo_v1270_historico.json'
    if previous_version=='1.27.0' and old_restricted.exists():
        old=json.loads(old_restricted.read_text())['models'][BRAZIL_RESTRICTED]
        if {s['label']:s for s in sources}=={s['label']:s for s in old}:
            sources=deepcopy(panel.models[BRAZIL_RESTRICTED])
    sources=_upgrade_france_presets(panel,sources,previous_version)
    updated=_refresh_legacy_latam_sources(panel,sources)
    from ancestralidade import MANDENKA_SUBSET, NORTH_AFRICAN_EXPANDED_POPULATIONS
    for src in updated:
        if src['label']=='Norte da África' and set(src['populations'])==set(NORTH_AFRICAN_EXPANDED_POPULATIONS):
            src['populations']=['Moroccan.HO']
            src.pop('optional_populations',None)
        if src['label']==SENEGAMBIA_LABEL and src['populations']==['Mandenka.HO']:
            src['populations']=[MANDENKA_SUBSET]
    labels={s['label'] for s in updated}
    preset_like=({IBERIAN_PENINSULAR_LABEL,'Golfo da Guiné','Bantos Ocidentais',
        'Bantos Orientais','Indígenas Americanos'} <= labels)
    if not preset_like:
        return updated
    from ancestralidade import SEPHARDIC_MENA_EUROPE_LABEL, SEPHARDIC_MENA_EUROPE_POPULATIONS, jewish_source
    for i,s in enumerate(updated):
        if s['label']==SEPHARDIC_MENA_EUROPE_LABEL and set(s['populations'])==set(SEPHARDIC_MENA_EUROPE_POPULATIONS):
            updated[i]=jewish_source(recent=True)
    for s in updated:
        if s['label']=='Indígenas Americanos' and set(s['populations'])=={'Surui.HO','Pima.HO','Mixtec.HO'}:
            s['populations']=NATIVE_AMERICAN_POPULATIONS.copy()
    # Existing custom Mandenka choices are never duplicated or moved silently.
    if len(updated)<16 and SENEGAMBIA_LABEL not in labels and not any(
            set(SENEGAMBIA_POPULATIONS)&set(s['populations']) for s in updated):
        i=next(i for i,s in enumerate(updated) if s['label']=='Golfo da Guiné')
        updated.insert(i+1,source(SENEGAMBIA_LABEL,SENEGAMBIA_POPULATIONS,'Subsaariano'))
    # Upgrade the complete, recognized no-immigrant preset only. Partial and
    # custom choices are preserved; never expand the controlled/recent model.
    from ancestralidade import (BRAZIL_NO_RECENT, SEPHARDIC_RECENT_POPULATIONS,
        NORTH_AFRICAN_EXPANDED_POPULATIONS, jewish_source)
    expected=deepcopy(panel.models[BRAZIL_NO_RECENT])
    for src in expected:
        if src['label']==SEPHARDIC_MENA_EUROPE_LABEL:src.update(jewish_source(recent=True))
        elif src['label']=='Norte da África':src['populations']=['Moroccan.HO']
    def signature(items):return {s['label']:s for s in items}
    if signature(updated)==signature(expected):
        updated=deepcopy(panel.models[BRAZIL_NO_RECENT])
    if previous_version!=VERSION:
        candidate=_brazil_reference_candidate(updated)
        if signature(candidate)==signature(expected):
            return deepcopy(panel.models[BRAZIL_NO_RECENT])
        for recipe in panel.models.values():
            if signature(candidate)==signature(recipe):
                return deepcopy(recipe)
    return _upgrade_france_presets(panel,updated,previous_version)



def _refresh_latam_sources_pre137(panel, sources, previous_version=None):
    """Migrate exact legacy presets to the controlled North African pool.
    A deliberately customized earlier model remains a valid comparison.
    """
    from copy import copy
    from cone_sul import CONE_SUL_IBERIAN_LABEL, CONE_SUL_INSULAR_LABEL, CONE_SUL_NATIVE_LABEL
    if any(s['label'] in (CONE_SUL_IBERIAN_LABEL,CONE_SUL_INSULAR_LABEL,CONE_SUL_NATIVE_LABEL)
           or any(p.startswith('ConeSul_') for p in s['populations']) for s in sources):
        return deepcopy(sources)
    if previous_version in ('1.34.0','1.35.0'):
        return deepcopy(sources)
    if previous_version==VERSION:
        return _refresh_previous_sources(panel,sources,previous_version)
    path=panel.folder/'modelo_v1332_historico.json'
    if not path.exists():
        return _refresh_previous_sources(panel,sources,previous_version)
    prior=json.loads(path.read_text())['models']
    legacy=copy(panel);legacy.models=prior
    # Normalize using the old recipes before matching the new exact defaults.
    normalized=_refresh_previous_sources(legacy,sources,previous_version)
    signature=lambda items:{s['label']:s for s in items}
    for name,recipe in prior.items():
        if signature(normalized)==signature(recipe):
            return deepcopy(panel.models[name])
    return normalized


def refresh_latam_sources(panel, sources, previous_version=None):
    from copy import copy
    if previous_version in (VERSION, '1.51.0', '1.50.0', '1.49.0') or sources in panel.models.values():
        return deepcopy(sources)
    if previous_version in ('1.48.1', '1.48.0', '1.47.0'):
        # Compare the whole recipe, never just a label or the first source.
        # A new-format custom export may intentionally omit Portugal.
        for name, model in panel.models.items():
            if pf.PORTUGAL not in model[0]['populations']:
                continue
            for profile in pf.PROFILES if previous_version != '1.47.0' else ('base',):
                updated, _ = pf.profile_sources(panel, name, profile)
                prior_main = deepcopy(updated[0])
                prior_main['populations'].remove(pf.PORTUGAL)
                prior_main.pop('optional_populations')
                if sources == [prior_main, *updated[1:]]:
                    return updated
        return deepcopy(sources)
    prior=copy(panel)
    prior.models=panel.previous_models
    # Unversioned Brazilian imports can combine a current mainland pool
    # with older defaults. Recognize a match only for the complete recipe.
    candidate=sources
    if not previous_version and sources:
        from ancestralidade import BRAZIL_NO_RECENT, BRAZIL_RECENT
        for name in (BRAZIL_NO_RECENT,BRAZIL_RECENT):
            main=panel.models[name][0]
            alias=dict(main,label='Ibéricos Peninsulares — Portugal & Espanha')
            if sources[0] in (main,alias):
                candidate=[prior.models[name][0],*sources[1:]]
                break
    normalized=_refresh_before_147(prior,candidate,previous_version)
    for name,original in prior.models.items():
        if normalized==original:
            return deepcopy(panel.models[name])
    return deepcopy(sources) if candidate is not sources else normalized


def _refresh_before_147(panel, sources, previous_version=None):
    """Migrate recognized presets only, keeping manual edits intact."""
    from copy import copy
    from ancestralidade import BRAZIL_INSULAR_LABEL, BRAZIL_NO_RECENT
    if previous_version in ('1.43.0','1.44.0','1.45.0','1.45.1'):
        # Move only the former default section for the two Caribbean Jewish references.
        sources=deepcopy(sources)
        for group in sources:
            if (group['section']==cb.LEGACY_JEWISH_SECTION and group['label']==cb.JEWISH_LABEL
                    and group['populations'] in ([cb.DOM_JEWISH],[cb.SEPHARDIC])):
                group['section']=cb.JEWISH_SECTION
    if previous_version=='1.45.0':
        updated=panel.models[cb.DOMINICAN]
        old=deepcopy(updated)
        old[1].update(populations=['Spanish_Baleares.HO','Spanish_Menorca.HO',*cb.CANARIES],
                      optional_populations=list(cb.CANARIES))
        return deepcopy(updated if sources==old else sources)
    if previous_version=='1.43.0':
        # Migrate only untouched 1.43 Caribbean recipes. Custom sources stay intact.
        for name in cb.GENERAL_PRESETS:
            updated=panel.models[name]
            if sources==[s for s in updated if s['label']!=cb.NORTH_AFRICA]:
                return deepcopy(updated)
        return deepcopy(sources)
    if previous_version in (VERSION, '1.41.0', '1.42.0', '1.44.0', '1.45.1', '1.46.0'):
        return deepcopy(sources)
    previous=copy(panel)
    previous.models=json.loads((panel.folder/'modelo_v1400_historico.json').read_text())['models']
    def match(items, models):
        sig={s['label']:s for s in items}
        if len(sig)!=len(items):
            return None
        return next((name for name,recipe in models.items() if sig=={s['label']:s for s in recipe}),None)
    if match(sources,panel.models):
        return deepcopy(sources)
    name=match(sources,previous.models)
    if name:
        return deepcopy(panel.models[name])
    if previous_version in ('1.39.0','1.40.0'):
        return deepcopy(sources)
    # Unversioned imports can contain the new island source alongside a
    # historical default. Only normalize it if the entire recipe matches.
    insular=panel.models[BRAZIL_NO_RECENT][1]
    split=any(s['label']==BRAZIL_INSULAR_LABEL for s in sources)
    candidate=[s for s in sources if s!=insular] if split else sources
    if split and len(candidate)!=len(sources)-1:
        return deepcopy(sources)
    if split:
        current_mainland=panel.models[BRAZIL_NO_RECENT][0]
        previous_mainland=previous.models[BRAZIL_NO_RECENT][0]
        alias=dict(current_mainland,label='Ibéricos Peninsulares — Portugal & Espanha')
        candidate=[previous_mainland if s in (current_mainland,alias) else s for s in candidate]
    normalized=_refresh_pre141(previous,candidate,previous_version)
    name=match(normalized,previous.models)
    if name:
        return deepcopy(panel.models[name])
    return deepcopy(sources) if split else normalized


def _refresh_pre141(panel,sources,previous_version):
    from copy import copy
    if previous_version==VERSION:
        return _refresh_latam_sources_pre137(panel,sources,previous_version)
    prior=json.loads((panel.folder/'modelo_v1360_historico.json').read_text())['models']
    signature=lambda items:{s['label']:s for s in items}
    for filename in ('modelo_v1380_historico.json','modelo_v1370_historico.json'):
        last=json.loads((panel.folder/filename).read_text())['models']
        for name,recipe in last.items():
            if signature(sources)==signature(recipe):
                return deepcopy(panel.models[name])
    for name,recipe in prior.items():
        if signature(sources)==signature(recipe):
            return deepcopy(panel.models[name])
    # Respect custom configurations saved in the immediately previous versions.
    if previous_version in ('1.34.0','1.35.0','1.36.0','1.37.0','1.38.0'):
        return deepcopy(sources)
    legacy=copy(panel);legacy.models=prior
    normalized=_refresh_latam_sources_pre137(legacy,sources,previous_version)
    for name,recipe in prior.items():
        if signature(normalized)==signature(recipe):
            return deepcopy(panel.models[name])
    # An older model can already have the exact expanded Gulf pool while
    # retaining another legacy source. Compare the corresponding prior pool
    # solely for recognizing defaults; never strip a custom pool on return.
    candidate=deepcopy(sources)
    for src in candidate:
        if src['label'] in ('Golfo da Guiné','Costa da Mina') and src['populations']==['Yoruba.HO','ESN.HO','Igbo.DG','Mende.HO','Mende.DG']:
            src['populations']=['Yoruba.HO','ESN.HO']
            converted=_refresh_latam_sources_pre137(legacy,candidate,previous_version)
            for name,recipe in prior.items():
                if signature(converted)==signature(recipe):
                    return deepcopy(panel.models[name])
            break
    return normalized


def migrate_preset_sources(panel,sources,preset,previous_version):
    """Move only exact former defaults; preserve explicitly customized models."""
    from ancestralidade import BRAZIL_RECENT,BRAZIL_CONTROLLED
    path=panel.folder/'modelo_v1260_historico.json'
    if previous_version=='1.26.0' and preset in (BRAZIL_RECENT,BRAZIL_CONTROLLED) and path.exists():
        previous=json.loads(path.read_text())['models'][preset]
        if {s['label']:s for s in sources}=={s['label']:s for s in previous}:
            return deepcopy(panel.models[preset])
    return refresh_latam_sources(panel,sources,previous_version=previous_version)
