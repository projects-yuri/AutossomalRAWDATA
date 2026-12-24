"""End-to-end guardrails for density, profile sizes and population balancing."""
from copy import deepcopy
from pathlib import Path
import json
import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from ancestralidade import Panel, VERSION, analyze, simulated_raw
import caribe as cb
import turquia_caucaso as tc
import perfis as pf
from cone_sul import CONE_SUL_NATIVE, southern_transitions
from i18n import translate
from modelos import validate_config
from nomes import WHY

ROOT=Path(__file__).resolve().parents[1]
P=Panel(ROOT/'referencias')


def test_catalog_and_all_profiles():
    assert len(P.models)==13 and set(WHY)==set(P.models)
    assert len(P.size_options)==82 and sum(map(len,P.size_options.values()))==222
    original=deepcopy(P.models)
    for model,sources in P.models.items():
        for lang in ('pt','en','es'):
            assert ' — ' in translate(model,lang)
            assert len(translate(WHY[model],lang))>40
        config=validate_config(P,dict(sources=sources))
        assert config['weighting']=='balanced' and config['spacing_cm']==.005
        view=pf.analysis_panel(P,sources)
        for s in sources:
            factors,groups=pf.group_plan(view,s,{},'balanced',{})
            assert (factors<=1).all() and (factors>0).all()
            weights=[g['weight'] for g in groups]
            assert max(weights)-min(weights)<=1
        if model==tc.MODEL:
            with pytest.raises(ValueError):pf.profile_sources(P,model,'italy')
            continue
        extra = 10 if model in list(P.models)[:6] else 0
        for profile in pf.PROFILES[1:]:
            recipe,sizes=pf.profile_sources(P,model,profile)
            view=pf.analysis_panel(P,recipe,sample_sizes=sizes,profile=profile)
            size=lambda s:sum(view.catalog_by_id[k]['n'] for k in s['populations'])
            if profile=='italy':
                assert [size(s) for s in recipe if s['label']==pf.ITALIAN_LABEL]==[23]
            elif profile=='insular':
                assert list(map(size,recipe[:2]))==[23+extra,35]
                assert all(view.catalog_by_id[k]['n']==4 for k in cb.CANARIES)
                assert set(recipe[1]['optional_populations'])==set(cb.CANARIES)
            else:
                assert size(recipe[0])==51+extra and size(recipe[1])<=15
            assert pf.match_profile(P,recipe,sizes)==(model,profile)
            cfg=validate_config(P,dict(sources=recipe,sample_sizes=sizes,profile=profile,version=VERSION))
            assert validate_config(P,json.loads(json.dumps(cfg)))==cfg
    assert original==P.models


def test_sample_size_versus_weight():
    s=deepcopy(P.models[cb.DOMINICAN][:2])
    s[0]['populations']=list(pf.CORE[:3])
    panel=pf.analysis_panel(P,s)
    freqs,cov,manifest=panel.frequencies(s)
    assert [g['weight'] for g in manifest[0]['balance_groups']]==[4,4,4]
    assert manifest[0]['n']==18
    ids=[P.index[k] for k in s[0]['populations']]
    scale=np.array([4/9,1,4/5])
    target=(P.z['ac'][:,ids]@scale+.5)/(2*(P.z['called'][:,ids]@scale)+1)
    np.testing.assert_allclose(freqs[:,0],target)
    orig,coverage,_=P.frequencies(s)
    np.testing.assert_array_equal(coverage,cov)
    assert np.max(abs(orig[:,0]-freqs[:,0]))>.01
    pop=pf.CORE[0]
    reduced=pf.analysis_panel(P,s,sample_sizes={pop:4},weight_caps={pop:3})
    _,_,manifest=reduced.frequencies(s)
    assert manifest[0]['n']==13 and manifest[0]['balance_groups'][0]['weight']==3
    assert reduced.z['called'][:,ids[0]].max()==4
    assert P.z['called'][:,ids[0]].max()==9 and P.catalog_by_id[pop]['n']==9
    full=pf.analysis_panel(P,s,weighting='observed')
    np.testing.assert_array_equal(full.frequencies(s)[0],orig)


def test_cohorts_do_not_double_the_weight_of_one_locality():
    src=P.models[cb.DOMINICAN][0]
    _,groups=pf.group_plan(P,src,{},'balanced',{})
    assert [g['selected'] for g in groups]==[9,4,8,8,8]
    assert [g['weight'] for g in groups]==[4]*5


@pytest.mark.parametrize('options',[
    {'sample_sizes':{'IberiaV66_Spanish':0}},{'sample_sizes':{'IberiaV66_Spanish':5}},
    {'sample_sizes':{'Italian_North.HO':4}},{'weight_caps':{'Spanish_Andalucia.HO':5}},
    {'weight_caps':{'IberiaV66_Spanish':True}},{'weight_caps':{'IberiaV66_Galicia':2}},
    {'weighting':'invalid'},{'profile':'bad'}])
def test_reject_unknown_or_impossible_counts(options):
    with pytest.raises(ValueError):validate_config(P,dict(sources=P.models[cb.DOMINICAN],**options))


def test_southern_transition_policy():
    ids=np.arange(len(P.z['chr']))
    ok=southern_transitions(P,ids)
    assert ok.sum()>1000
    for pop in CONE_SUL_NATIVE[:2]:
        assert (P.z['called'][ok,P.index[pop]]==5).all()
    assert set(np.char.add(P.z['a1'][ok],P.z['a2'][ok]))<={'AG','GA','TC','CT'}


def test_ui_change_profile_sizes_and_import():
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=75).run()
    def choose(key,value):
        next(box for box in at.selectbox if box.key and box.key.startswith(key)).select(value).run()
        assert not at.exception and not at.error
    choose('model_region',cb.REGION)
    choose('preset',cb.DOMINICAN)
    choose('profile_choice','insular')
    assert at.session_state.active_profile=='insular'
    assert len(at.session_state.sample_sizes)==8
    choose('language','en')
    assert any('Insular Iberian · 35' in box.label for box in at.expander)
    choose('profile_choice','base')
    choose('size_',4)
    choose('cap_',3)
    assert at.session_state.active_profile=='custom'
    choose('language','es')
    assert at.session_state.weight_caps=={pf.CORE[0]:3}
    assert at.session_state.sample_sizes=={pf.CORE[0]:4}
    choose('model_region',tc.REGION)
    assert not at.session_state.weight_caps and not at.session_state.sample_sizes
    assert at.selectbox(key='profile_choice').disabled
    recipe,sizes=pf.profile_sources(P,cb.CRIOLLO,'italy')
    config=validate_config(P,dict(sources=recipe,profile='italy',sample_sizes=sizes))
    at.file_uploader(key='model_upload').set_value(('recipe.json',json.dumps(config).encode(),'application/json')).run()
    next(b for b in at.button if b.label==translate('Aplicar modelo importado','es')).click().run()
    assert not at.exception and not at.error
    assert at.session_state.preset==cb.CRIOLLO and at.session_state.active_profile=='italy'
    assert at.session_state.sources==recipe and at.session_state.sample_sizes==sizes
