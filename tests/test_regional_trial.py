"""Regional proxies are opt-in, honest about their origin and comparable."""
from copy import deepcopy
import json
from pathlib import Path
import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from ancestralidade import Panel, BRAZIL_NO_RECENT, BRAZIL_CONTROLLED, VERSION
from modelos import validate_config, config_bytes
from i18n import translate
from similaridade import candidate_groups, similarity_items
from diagnosticos import jewish_variants, bantu_variants
import nomes
import perfis as pf

ROOT = Path(__file__).resolve().parents[1]
P = Panel(ROOT/'referencias')
MODELS = (BRAZIL_NO_RECENT, BRAZIL_CONTROLLED)
PROFILE = pf.REGIONAL_TRIAL


def config(preset):
    sources,sizes = pf.profile_sources(P,preset,PROFILE)
    return validate_config(P,dict(sources=sources,sample_sizes=sizes,profile=PROFILE,version=VERSION))


def test_only_the_intended_models_and_no_change_to_defaults():
    original = deepcopy(P.models)
    for preset in P.models:
        assert (PROFILE in pf.available_profiles(preset)) == (preset in MODELS)
        if preset not in MODELS:
            with pytest.raises(ValueError):
                pf.profile_sources(P,preset,PROFILE)
    for preset in MODELS:
        cfg = config(preset)
        assert validate_config(P,json.loads(config_bytes(cfg))) == cfg
        assert pf.match_profile(P,cfg['sources'],cfg['sample_sizes']) == (preset,PROFILE)
        fake = deepcopy(cfg)
        fake['sources'][0]['populations'].append('Spanish_Murcia.HO')
        with pytest.raises(ValueError):
            validate_config(P,fake)
    assert original == P.models


@pytest.mark.parametrize('preset',MODELS)
def test_counts_and_snp_coverage(preset):
    cfg = config(preset)
    s = cfg['sources']
    view = pf.analysis_panel(P,s,**pf.options_for(cfg))
    freq,coverage,manifest = view.frequencies(s)
    extra = [8,7,4] if preset == BRAZIL_CONTROLLED else []
    assert [r['n'] for r in manifest] == [24,9,*extra,8,9,8,10,9,10,5,8,10,8]
    for row in manifest:
        assert len({g['weight'] for g in row['balance_groups']}) == 1
    assert [g['weight'] for g in manifest[0]['balance_groups']] == [4]*4
    assert [g['weight'] for g in manifest[-1]['balance_groups']] == [4,4]
    assert s[1:-1] == P.models[preset][1:-1]
    missing = P.z['called'][:,P.index[pf.PORTUGAL]] == 0
    assert missing.sum()>10000 and (coverage[missing,0]>=.8).sum()>10000
    assert (s[0]['optional_populations'] == [pf.PORTUGAL] and
            s[0]['populations'] == [*pf.REGIONAL_MAINLAND,pf.PORTUGAL])
    assert [g for _,g in candidate_groups(view,s,0)] == [[p] for p in pf.REGIONAL_MAINLAND]
    assert [g for _,g in candidate_groups(view,s,-1)] == [list(pf.EAST_SEPHARDIC),list(pf.MAGHREB_JEWISH)]
    for _,other in bantu_variants(s)+jewish_variants(s,profile=PROFILE):
        opts=pf.options_for(cfg,other)
        fit=pf.analysis_panel(P,other,**opts)
        f,_,_=fit.frequencies(other)
        for i,src in enumerate(other):
            if src in s:
                np.testing.assert_allclose(f[:,i],freq[:,s.index(src)],atol=1e-12)


def test_stale_profile_does_not_block_opening():
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60).run()
    for invalid in ('retired_profile', PROFILE):
        at.session_state.active_profile = invalid
        at.session_state.pending_preset = 'retired_model'
        at.run()
        assert not at.error and not at.exception
        assert at.session_state.active_profile=='base'
        assert at.session_state.sources==P.models[BRAZIL_NO_RECENT]


@pytest.mark.parametrize('preset',MODELS)
def test_website_and_downloads(preset):
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=180).run()
    at.selectbox(key='preset').select(preset).run()
    at.selectbox(key='profile_choice').select(PROFILE).run()
    for lang in ('en','es','pt'):
        at.selectbox(key='language').select(lang).run()
        assert not at.error and not at.exception
        assert at.session_state.active_profile==PROFILE
        assert len(set(at.multiselect[0].options)) == len(P.catalog)
        assert any(c.value==translate(nomes.REGIONAL_LIMIT,lang) for c in at.caption)
        assert translate(nomes.BR_PROFILES[PROFILE],lang) in at.selectbox(key='profile_choice').options
    for label in ['Carregar modelo','Carregar demonstração','Analisar DNA']:
        next(b for b in at.button if b.label==label).click().run()
        assert not at.error and not at.exception
        assert at.session_state.sources == config(preset)['sources']
    result=at.session_state.result
    assert result['qc']['profile']==PROFILE
    assert result['qc']['n_chromosomes']==22
    assert result['optimizer']['converged']
    assert result['qc']['n_snps']>14000
    assert sum(r['percent'] for r in result['rows']) == pytest.approx(100)
    assert at.session_state.downloads['ancestralidade.png'].startswith(b'\x89PNG')
    for i,n in [(0,3),(1,3),(-1,2)]:
        label = result['config']['sources'][i]['label']
        row = next(r for r in result['rows'] if r['source']==label)
        info = result['similarity']['sources'][label]
        assert info['experimental_proxies']
        assert info['basis']=='matched_allele_depth_expected_log_likelihood'
        assert len(info['candidates']) == len(similarity_items(result,row)) == n
        for candidate in info['candidates']:
            for lang in ['en','es']:
                assert translate(candidate['label'],lang)!=candidate['label'] or 'aprox.' not in candidate['label']
            for ext in ('relatorio.html','similaridade.csv'):
                assert candidate['label'] in at.session_state.downloads[ext].decode()
    at.selectbox(key='profile_choice').select('base').run()
    assert at.session_state.sources==P.models[preset] and not at.session_state.sample_sizes
