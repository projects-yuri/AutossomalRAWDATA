"""Brazilian Colonial Portuguese-only profile, using synthetic targets."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

import nomes
import perfis as pf
from ancestralidade import Panel, BRAZIL_NO_RECENT, BRAZIL_RECENT, VERSION, JEWISH_PROXY_NOTE
from diagnosticos import portugal_variants
from i18n import translate
from modelos import validate_config, config_bytes
from similaridade import candidate_groups
from scripts.audit_portugal_trial import omit


ROOT = Path(__file__).resolve().parents[1]
P = Panel(ROOT/'referencias')
TRIAL = pf.PORTUGAL_TRIAL


def recipe():
    sources, sizes = pf.profile_sources(P,BRAZIL_NO_RECENT,TRIAL)
    return validate_config(P,dict(version=VERSION, sources=sources, sample_sizes=sizes, profile=TRIAL))


def test_experiment_scope_and_population_weights():
    original = deepcopy(P.models)
    for preset in P.models:
        if preset == BRAZIL_NO_RECENT:
            assert TRIAL in pf.available_profiles(preset)
        else:
            assert TRIAL not in pf.available_profiles(preset)
            with pytest.raises(ValueError):
                pf.profile_sources(P,preset,TRIAL)
    cfg = recipe()
    source = cfg['sources']
    assert source[1:] == original[BRAZIL_NO_RECENT][1:]
    assert source[0]['populations'] == [pf.PORTUGAL]
    assert not source[0].get('optional_populations')
    assert pf.match_profile(P,source,cfg['sample_sizes']) == (BRAZIL_NO_RECENT,TRIAL)
    assert validate_config(P,json.loads(config_bytes(cfg))) == cfg
    for bad in (dict(sources=original[BRAZIL_NO_RECENT]), dict(sample_sizes={})):
        with pytest.raises(ValueError):
            validate_config(P,dict(cfg,**bad))
    v = pf.analysis_panel(P,source,**pf.options_for(cfg))
    freq, cov, manifest = v.frequencies(source)
    assert [r['n'] for r in manifest] == [10,9,8,9,8,10,9,10,5,8,10,10]
    for m in manifest:
        assert len({r['weight'] for r in m['balance_groups']}) == 1
        assert all(0 < r['weight'] <= r['selected'] for r in m['balance_groups'])
    for pop, n in cfg['sample_sizes'].items():
        assert v.catalog_by_id[pop]['n'] == n < P.catalog_by_id[pop]['n']
        assert v.z['called'][:,v.index[pop]].max() == n
    col = P.index[pf.PORTUGAL]
    np.testing.assert_allclose(freq[:,0], (P.z['ac'][:,col]+.5)/(2*P.z['called'][:,col]+1.))
    np.testing.assert_array_equal(cov[:,0],P.z['called'][:,col]/10)
    assert candidate_groups(v,source,0)==[('Portugal',[pf.PORTUGAL])]
    assert len(candidate_groups(v,source,6))==2
    assert len(candidate_groups(v,source,11))==3
    assert P.models == original


def test_only_the_mainland_changes_in_the_control():
    cfg = recipe()
    for mode in ('balanced','observed'):
        cfg.update(weighting=mode, weight_caps={'Semo2019_Nyaneka':2})
        before = deepcopy(cfg)
        variants = portugal_variants(P,cfg)
        views = [pf.analysis_panel(P,s,**opts).frequencies(s) for _,s,opts in variants]
        assert [m[0]['n'] for _,_,m in views] == [10,200,200]
        for index in (0,1):
            np.testing.assert_array_equal(views[0][index][:,1:],views[1][index][:,1:])
        assert not np.array_equal(views[0][0][:,0],views[1][0][:,0])
        assert cfg == before


def test_holdout_excludes_target_from_training_counts():
    calls = np.zeros((len(P.z['chr']),10),dtype=np.int8)
    calls[:,2] = 2
    calls[0,:2] = -1
    target = P.index[pf.PORTUGAL]
    other = omit(P,calls,2)
    assert P.catalog_by_id[pf.PORTUGAL]['n']==10
    assert other.catalog_by_id[pf.PORTUGAL]['n']==9
    assert not other.z['ac'][:,target].any()
    assert other.z['called'][0,target]==0
    assert other.z['called'][1,target]==9


def test_profile_selection_load_and_import():
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=100).run()
    assert nomes.BR_PROFILES[TRIAL] not in at.selectbox(key='profile_choice').options
    at.file_uploader(key='model_upload').set_value(('old.json',config_bytes(recipe()),'application/json')).run()
    next(b for b in at.button if b.label=='Aplicar modelo importado').click().run()
    next(b for b in at.button if b.label=='Carregar modelo').click().run()
    for loc in ('en','es','pt'):
        at.selectbox(key='language').select(loc).run()
        assert not at.exception and not at.error
        assert at.session_state.active_profile == TRIAL
        assert translate(nomes.BR_PROFILES[TRIAL],loc) in at.selectbox(key='profile_choice').options
        assert any(c.value==translate(nomes.TRIAL_LIMIT,loc) for c in at.caption)
    at.selectbox(key='preset').select(BRAZIL_RECENT).run()
    assert at.session_state.active_profile=='base'
    assert nomes.BR_PROFILES[TRIAL] not in at.selectbox(key='profile_choice').options
    at.file_uploader(key='model_upload').set_value(('pt.json',config_bytes(recipe()),'application/json')).run()
    next(b for b in at.button if b.label=='Aplicar modelo importado').click().run()
    assert not at.exception and at.session_state.active_profile == TRIAL
    assert at.session_state.sample_sizes == pf.TRIAL_SIZES
    at.selectbox(key='profile_choice').select('base').run()
    assert not at.exception and not at.error
    assert at.session_state.sources==P.models[BRAZIL_NO_RECENT]
    assert at.session_state.sample_sizes=={}


def test_same_snp_comparison_only_for_matching_result():
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=240).run()
    assert nomes.BR_PROFILES[TRIAL] not in at.selectbox(key='profile_choice').options
    at.file_uploader(key='model_upload').set_value(('old.json',config_bytes(recipe()),'application/json')).run()
    next(b for b in at.button if b.label=='Aplicar modelo importado').click().run()
    for name in ['Carregar demonstração','Analisar DNA']:
        next(b for b in at.button if b.label==name).click().run()
        assert not at.exception and not at.error
    main = at.session_state.result
    assert any(c.value==nomes.TRIAL_AUDIT for c in at.caption)
    assert all(c.value!=JEWISH_PROXY_NOTE for c in at.caption)
    assert main['config']['profile']==TRIAL
    assert main['simulation'] and main['optimizer']['converged']
    assert main['qc']['n_chromosomes']==22
    support=main['qc']['reference_metrics'][0]['populations']
    assert len(support)==1 and support[0]['required'] and support[0]['covered_snps']==main['qc']['n_snps']
    assert main['similarity']['sources']['Península Ibérica']['status']=='single_reference'
    assert 'Referência peninsular única' in at.session_state.downloads['relatorio.html'].decode()
    assert at.session_state.downloads['ancestralidade.png'].startswith(b'\x89PNG')
    before=deepcopy(main['rows'])
    at.button(key='compare_portugal').click().run()
    assert not at.exception and not at.error
    comparison=at.session_state.portugal_comparison[1]
    assert 200<=comparison['n_snps']<=main['qc']['n_snps']
    assert len(comparison['rows'])==12 and len(comparison['analyzed_loci_sha256'])==64
    for k in ('portugal','mixed','baseline'):
        assert sum(r[k] for r in comparison['rows']) == pytest.approx(100)
    assert before==at.session_state.result['rows']
    at.text_input(key='sample_name').set_value('Outro relatório').run()
    assert at.button(key='compare_portugal').disabled
    next(b for b in at.button if b.label=='Limpar esta análise').click().run()
    assert 'portugal_comparison' not in at.session_state
