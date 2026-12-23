"""Caribbean reference provenance, control, exports and selector."""
from copy import deepcopy
from pathlib import Path
import json
import zipfile
import numpy as np
import pytest
from streamlit.testing.v1 import AppTest
import caribe as cb
from ancestralidade import (Panel, VERSION, analyze, export_result, render_html,
                            source, transversion_mask, simulated_raw)
from cone_sul import CONE_SUL_COLONIAL, CONE_SUL_MODERN, CONE_SUL_NATIVE_LABEL
from i18n import translate
from modelos import validate_config
from similaridade import similarity_items

ROOT=Path(__file__).resolve().parents[1]
P=Panel(ROOT/'referencias')


@pytest.mark.parametrize('name,base,n',[(cb.COLONIAL,CONE_SUL_COLONIAL,84),(cb.MODERN,CONE_SUL_MODERN,98)])
def test_exact_composition(name,base,n):
    recipe=P.models[name]
    assert validate_config(P,dict(version=VERSION,sources=recipe))['sources']==recipe
    expected=[s for s in P.models[base] if s['label'] not in
              (CONE_SUL_NATIVE_LABEL,'Norte da África','Judeu Ashkenazi','Judeu Sefardita — MENA & Europa')]
    assert recipe[:-2]==expected
    assert recipe[-2:]==[source(cb.NATIVE,list(cb.ISLANDS),'Indígena americano'),
                          source(cb.JEWISH_LABEL,[cb.SEPHARDIC],cb.JEWISH_SECTION)]
    ids=[i for s in recipe for i in s['populations']]
    assert sum(P.catalog_by_id[i]['n'] for i in ids)==n
    assert not any(any(term in i for term in ['Ashkenazi','Moroccan','Mozabite','Algerian']) for i in ids)
    assert P.catalog_by_id[cb.SEPHARDIC]['n']==2
    assert P.catalog_by_id[cb.SEPHARDIC]['subset_of']=='ConeSul_TurkishJew4'
    for parent in ('Turkish_Jew.HO','ConeSul_TurkishJew4'):
        with pytest.raises(ValueError,match='subamostra'):
            P.validate_sources(recipe+[source('Controle',[parent],cb.JEWISH_SECTION)])
    assert all(not cb.is_caribbean(r) for k,r in P.models.items() if k not in cb.PRESETS)


def test_ancient_cohorts_and_allele_counts():
    recipe=P.models[cb.COLONIAL]
    assert [P.catalog_by_id[k]['n'] for k in cb.ISLANDS]==[5,5,5,4,2,2]
    for key in cb.ISLANDS:
        entry=P.catalog_by_id[key]
        assert entry['latest_date_ce']<1492 and entry['minimum_tv_coverage']>=.7
        assert entry['period']=='precolonial' and entry['ploidy']==1
        assert (P.z['ac'][:,P.index[key]]%2==0).all()
    cols=[P.index[k] for k in cb.ISLANDS]
    freqs,cov,_=P.frequencies(recipe)
    expected=(P.z['ac'][:,cols].sum(1)/2+.5)/(P.z['called'][:,cols].sum(1)+1)
    np.testing.assert_allclose(freqs[:,-2],expected)
    assert (transversion_mask(P.z)&(cov>=.8).all(1)).sum()>1000


def synthetic(recipe,seed,native=.25):
    probs,_,_=P.frequencies(recipe)
    f=probs[:,0]*(.75-native)+probs[:,[s['label'] for s in recipe].index('Golfo da Guiné')]*.25+native*probs[:,-2]
    g=np.random.default_rng(seed).binomial(2,f)
    z=P.z
    return ('# build 37\n'+'\n'.join(f'{rs}\t{ch}\t{pos}\t'+str(a)*int(d)+str(b)*int(2-d)
            for rs,ch,pos,a,b,d in zip(z['rsid'],z['chr'],z['pos'],z['a1'],z['a2'],g))).encode()


@pytest.mark.parametrize('name',cb.PRESETS)
def test_ranking_and_exports(name,tmp_path):
    recipe=P.models[name]
    before=deepcopy(recipe)
    out=analyze(P,synthetic(recipe,56),recipe,name='Simulação')
    assert recipe==before and out['optimizer']['converged']
    assert sum(r['percent'] for r in out['rows'])==pytest.approx(100)
    assert out['qc']['n_chromosomes']==22 and out['qc']['n_snps']>=500
    assert cb.WARNING in out['warnings'] and not any('Uruguai' in w for w in out['warnings'])
    info=out['similarity']['sources'][cb.NATIVE]
    assert info['status']=='ranked' and info['common_snps']>=200
    assert info['max_alleles_per_locus']==2
    assert {c['label'] for c in info['candidates']}==set(cb.ISLANDS.values())
    assert all(c['chromosomes_tested']<=22 for c in info['candidates'])
    assert len(similarity_items(out,{'source':cb.NATIVE}))==3
    control=out['qc']['sephardic_control']
    assert control['loci_sha256']==out['qc']['analyzed_loci_sha256']
    assert control['log_likelihood_full']==pytest.approx(out['optimizer']['log_likelihood'])
    delta=2*(control['log_likelihood_full']-control['log_likelihood_reduced'])-np.log(out['qc']['n_snps'])
    assert control['delta_bic_reduced_minus_full']==pytest.approx(delta)
    assert control['status']==('favored' if delta>0 else 'weak')
    for lang in ('pt','en','es'):
        page=render_html(out,lang,show_references=False)
        assert translate(cb.NATIVE,lang) in page
        assert not any(key in page for key in ('Uruguai','Uruguay','Ashkenazi','MENA','North Africa','Norte da África'))
        with zipfile.ZipFile(export_result(out,tmp_path/lang,lang)) as z:
            assert not z.testzip()
            assert validate_config(P,json.loads(z.read('modelo.json')))['sources']==recipe
            assert z.read('ancestralidade.png').startswith(b'\x89PNG')
            assert translate(cb.NATIVE,lang) in z.read('similaridade.csv').decode()
            assert json.loads(z.read('resultado.json'))['rows']==out['rows']


def test_weak_signal_keeps_estimate_and_adds_warning():
    from unittest.mock import patch
    recipe=P.models[cb.MODERN]
    raw=synthetic(recipe,56)
    out=analyze(P,raw,recipe)
    with patch.object(cb,'compare_sephardic',return_value=None):
        original=analyze(P,raw,recipe)
    assert original['rows']==out['rows']
    assert out['qc']['sephardic_control']['status']=='weak'
    assert cb.WEAK_NOTE in out['warnings']
    assert similarity_items(out,{'source':cb.JEWISH_LABEL})==[(cb.WEAK,'neutral')]
    assert cb.WEAK in render_html(out,show_references=False)


def test_caribbean_selector():
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=90).run()
    at.selectbox(key='model_region').select(cb.REGION).run()
    assert at.session_state.sources==P.models[cb.COLONIAL]
    at.selectbox(key='preset').select(cb.MODERN).run()
    for lang in ('en','es','pt'):
        at.selectbox(key='language').select(lang).run()
        assert not at.exception and at.session_state.sources==P.models[cb.MODERN]
        assert at.selectbox(key='model_region').options[-1]==translate(cb.REGION,lang)
        assert at.selectbox(key='preset').options==[translate(k,lang) for k in cb.PRESETS]
    at.file_uploader(key='raw_upload_0').set_value(('demo.txt',synthetic(P.models[cb.MODERN],56),'text/plain')).run()
    next(b for b in at.button if b.label=='Analisar DNA').click().run()
    assert not at.exception and not at.error
    assert 'similaridade.csv' in at.session_state.downloads
    assert at.session_state.result['qc']['sephardic_control']['status']=='weak'
    at.selectbox(key='model_region').select('Cone Sul').run()
    assert at.session_state.result is None and at.session_state.sources==P.models[CONE_SUL_COLONIAL]
