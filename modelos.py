"""Model editing and validation shared by the Streamlit UI and its tests."""
from copy import deepcopy
import json
from ancestralidade import SECTIONS, VERSION, european_sources


def configure_population(panel, sources, population, action='replace', target=0):
    if population not in panel.catalog_by_id:
        raise ValueError('Escolha uma população do catálogo.')
    sources=deepcopy(sources)
    info=panel.catalog_by_id[population]
    if action=='replace':
        if not isinstance(target,int) or not 0<=target<len(sources):
            raise ValueError('Escolha uma fonte para substituir.')
        sources[target].update(label=info['label'],section=info['region'],populations=[population])
        for i,s in enumerate(sources):
            if i!=target:
                s['populations']=[p for p in s['populations'] if p!=population]
    elif action=='add':
        for s in sources:
            s['populations']=[p for p in s['populations'] if p!=population]
        sources=[s for s in sources if s['populations']]
        if len(sources)>=16:
            raise ValueError('Use no máximo 16 fontes. Remova uma antes de adicionar.')
        label=info['label']
        existing={s['label'] for s in sources}
        suffix=2
        while label in existing:
            label=f"{info['label']} ({suffix})";suffix+=1
        sources.append(dict(label=label,section=info['region'],populations=[population]))
    else:
        raise ValueError('Ação inválida.')
    return [s for s in sources if s['populations']]


def validate_config(panel, payload):
    if not isinstance(payload,dict) or not isinstance(payload.get('sources'),list):
        raise ValueError('O JSON precisa conter uma lista de fontes em sources.')
    sources=deepcopy(payload['sources'])
    # Retain only supported fields; do not import arbitrary app state.
    clean=[dict(label=str(s['label']).strip(),section=s['section'],populations=list(s['populations'])) for s in sources]
    panel.validate_sources(clean)
    build=str(payload.get('build','37'))
    if build!='37':
        raise ValueError('Este painel usa apenas build 37.')
    spacing=float(payload.get('spacing_cm',.02))
    generations=float(payload.get('generations',8))
    coverage=float(payload.get('reference_min_coverage',.8))
    if not .005<=spacing<=.1 or not 1<=generations<=30 or not generations.is_integer() or not .5<=coverage<=1:
        raise ValueError('Os parâmetros do modelo estão fora dos limites permitidos.')
    return dict(version=VERSION,sources=clean,build=build,spacing_cm=spacing,
                generations=int(generations),reference_min_coverage=coverage)


def config_bytes(config):
    return json.dumps(config,ensure_ascii=False,indent=2).encode('utf-8')


def refresh_latam_sources(panel, sources):
    """Upgrade recognizable Latin defaults; preserve custom reference selections."""
    cleaned=deepcopy(sources)
    defaults={s['label']:s for s in panel.models['América Latina']}
    mainland=set(european_sources(panel.catalog)[0]['populations'])
    old_broad95={'English_Cornwall.HO','English_Kent.HO','French.HO',
                 'French_Brittany.HO','Orcadian.HO','Norwegian.HO','Icelandic.HO'}
    old_pan={p['id'] for p in panel.catalog if p['region']=='Europeu'
        and not p['id'].startswith(('Spanish_','Canary2018_','IberiaV66_','English_','EnglishV66_'))
        and p['id'] not in ['Basque_Spanish.HO','Basque.HO','IBS_CanaryIslands.HO']}
    old_ib=[s for s in cleaned if s['label'] in ('Ibérico','Ibérico — Peninsular')
            and set(s['populations']) in (mainland,set(defaults['Ibérico']['populations']))]
    old_broad=[s for s in cleaned if s['label']=='Broadly European'
               and set(s['populations']) in (old_pan,old_broad95)]
    if not (old_ib and old_broad):
        return cleaned
    mediterranean=defaults['Mediterrâneo']
    # Never silently move Mediterranean populations out of a custom source.
    if any(set(s['populations']) & set(mediterranean['populations'])
           for s in cleaned if s not in old_broad):
        return cleaned
    old_west={'Kongo.DG','Semo2019_Umbundu'}
    old_jew={'Jew_Ashkenazi.HO','Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO'}
    updated=[]
    for src in cleaned:
        if src in old_ib:
            src=deepcopy(defaults['Ibérico'])
        elif src in old_broad:
            updated.extend([deepcopy(defaults['Broadly European']),deepcopy(mediterranean)])
            continue
        elif src['label']=='Ibérico — Atlântico' and all(
                p.startswith('Canary2018_') or p=='IBS_CanaryIslands.HO' for p in src['populations']):
            continue
        elif ((src['label']=='Bantos Ocidentais' and set(src['populations'])==old_west)
              or (src['label']=='Judeu sefardita — proxy judaico amplo' and set(src['populations'])==old_jew)):
            candidate=defaults[src['label']]
            added=set(candidate['populations'])-set(src['populations'])
            if not any(added & set(other['populations']) for other in cleaned if other is not src):
                src=deepcopy(candidate)
        updated.append(src)
    return updated
