from _reference_revision_expectations import expected_iberian_split
import json
from copy import deepcopy
from pathlib import Path
from ancestralidade import Panel,VERSION
from modelos import validate_config
from similaridade import candidate_groups
from i18n import translate

ROOT=Path(__file__).resolve().parents[1]

def test_gulf_expansion_and_migration():
    p=Panel(ROOT/'referencias')
    previous=json.loads((p.folder/'modelo_v1360_historico.json').read_text())['models']
    assert p.manifest['gulf_guinea']['cohorts'][0]['n']==2
    for name,old in previous.items():
        new=p.models[name]
        expected=deepcopy(old)
        next(s for s in expected if s['label']=='Golfo da Guiné')['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
        if name=='Cone Sul — Modelo Moderno (Imigrantes Controlados)':
            expected=[x for x in expected if x['label']!='França']
            germany=next(x for x in expected if x['label']=='Alemanha & Europa Central')
            germany['populations']=['German_Controlled4_GSE73996']
            germany.pop('optional_populations',None)
        assert new==expected_iberian_split(expected)
        assert validate_config(p,dict(version='1.36.0',sources=old))['sources']==new
        custom=deepcopy(old)
        next(s for s in custom if s['label']=='Golfo da Guiné')['populations'].append('Igbo.DG')
        assert validate_config(p,dict(version='1.36.0',sources=custom))['sources']==custom
        j=next(i for i,s in enumerate(new) if s['label']=='Golfo da Guiné')
        n=sum(p.catalog_by_id[x]['n'] for x in new[j]['populations'])
        assert n==(13 if name.startswith('Cone Sul') else 34)
        groups=dict(candidate_groups(p,new,j))
        assert groups['Mende']==['Mende.HO','Mende.DG']
        assert len(groups)==4

def test_region_filter_locales_and_return():
    from streamlit.testing.v1 import AppTest
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
    assert not at.exception
    assert at.selectbox(key='model_region').label=='Regiões / Países'
    assert at.selectbox(key='model_region').options==['Brasil','Cone Sul','Turquia e Cáucaso','Caribe']
    assert len(at.selectbox(key='preset').options)==6
    at.selectbox(key='model_region').select('Cone Sul').run()
    assert len(at.selectbox(key='preset').options)==2
    for lang in ('en','es','pt'):
        at.selectbox(key='language').select(lang).run()
        assert not at.exception
        assert at.selectbox(key='model_region').label==translate('Regiões / Países',lang)
        assert at.session_state.model_region=='Cone Sul'
        assert len(at.selectbox(key='preset').options)==2
    at.selectbox(key='model_region').select('Brasil').run()
    assert not at.exception and len(at.selectbox(key='preset').options)==6
    assert at.session_state.preset.startswith('Brasil')
