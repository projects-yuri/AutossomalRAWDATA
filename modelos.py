"""Model editing and validation shared by the Streamlit UI and its tests."""
from copy import deepcopy
import json
from ancestralidade import SECTIONS, VERSION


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


def remove_atlantic_sources(sources):
    """Migrate a pre-1.4.1 Latin American selection without changing other pools."""
    cleaned=[]
    for src in deepcopy(sources):
        src['populations']=[p for p in src['populations']
            if p!='IBS_CanaryIslands.HO' and not p.startswith('Canary2018_')]
        if not src['populations']:
            continue
        if src['label'] in ('Ibérico — Peninsular','Ibérico — Atlântico'):
            src['label']='Ibérico'
        cleaned.append(src)
    return cleaned
