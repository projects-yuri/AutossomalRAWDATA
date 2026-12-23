"""Modern regional reference integrity, balanced scoring and UI regression tests."""
from copy import deepcopy
from itertools import combinations
from pathlib import Path
import io
import json
import zipfile
import numpy as np
import pytest
from streamlit.testing.v1 import AppTest
from ancestralidade import Panel, VERSION, unpack_raw, simulated_raw, analyze, render_html, export_result
from i18n import translate
from modelos import validate_config
from similaridade import candidate_groups, score_candidates
import turquia_caucaso as tc

ROOT=Path(__file__).resolve().parents[1]
P=Panel(ROOT/'referencias')
S=P.models[tc.MODEL]


def test_regional_sources():
    meta=P.manifest['turquia_caucaso']
    ids=[p for s in S for p in s['populations']]
    assert len(set(ids))==len(ids)==25 and len(S)==10
    assert {s['label']:sum(P.catalog_by_id[x]['n'] for x in s['populations']) for s in S}=={
        'Turquia':48,'Armênia':22,'Geórgia':12,'Azerbaijão':12,'Cáucaso do Norte':25,
        'Daguestão':26,'Curdos':8,'Grécia e Chipre':18,'Irã':15,'Líbano':3}
    all_entries=meta['cohorts']+meta['verified_existing']
    assert meta['individual_count']==sum(c['n'] for c in all_entries)==189
    assert set(ids)=={c['id'] for c in all_entries}
    assert all(c['ploidy']==2 and c['source'].endswith('.HO') for c in all_entries)
    assert P.catalog_by_id['TC_Adana']['localities']==['Adana']
    assert P.catalog_by_id['TC_Lebanon3']['subset_of']=='Lebanese.HO'
    assert [len(candidate_groups(P,S,i)) for i in range(3)]==[6,3,2]
    assert set(dict(candidate_groups(P,S,0)))=={'Istambul','Adana','Trabzon','Aydın','Balıkesir','Kayseri'}
    assert set(dict(candidate_groups(P,S,2)))=={'Tbilisi','Zugdidi · Mingrélia'}
    assert validate_config(P,dict(version=VERSION,sources=S))['sources']==S
    for key in ('Lebanese.HO','Turkish_West.HO'):
        with pytest.raises(ValueError,match='subamostra'):
            P.validate_sources(S+[dict(label='Extra',populations=[key],section=tc.REGION)])
    assert all(not tc.regional_model(src) for name,src in P.models.items() if name!=tc.MODEL)


def test_matched_score_against_exact_enumeration():
    # Conditional states include both a homo-source and a mixed-source pair.
    n=300
    g=np.arange(n)%3
    P0=np.tile([.25,.7],(n,1))
    context=np.tile([[.5,.3],[.2,0]],(n,1,1))
    mask=np.ones(n,dtype=bool)
    counts=[(np.full(n,a),np.full(n,m)) for a,m in [(3,6),(1,4)]]
    af=[(a+.5)/(m+1) for a,m in counts]
    parts=[]
    scores,keep,mass=score_candidates(P0,g,context,0,af,mask,counts,parts)
    brute=[]
    for draw in combinations([1,1,1,0,0,0],4):
        f=np.full(n,(sum(draw)+.5)/5)
        brute.append(score_candidates(P0,g,context,0,[f],mask)[0][0])
    assert np.all(keep) and mass==300
    np.testing.assert_allclose(scores,[np.mean(brute),score_candidates(P0,g,context,0,af,mask)[0][1]])
    np.testing.assert_allclose(np.mean(parts,axis=1),scores)
    assert score_candidates(P0,g,context,0,af,mask & (np.arange(n)<120),counts)[0]==[]
    rec=[{},{}]
    tc.record_stability(rec,[np.array([-1,-1,-4]),np.array([-3,-4,-1])],np.arange(3))
    assert [x['first_without_one_chromosome'] for x in rec]==[2,2]  # includes a tie


def test_report_and_model_roundtrip(tmp_path):
    original=deepcopy(S)
    raw=b'\n'.join(simulated_raw(P).splitlines()[:4003])
    out=analyze(P,raw,S)
    assert original==S and out['optimizer']['converged']
    assert sum(r['percent'] for r in out['rows'])==pytest.approx(100)
    assert out['similarity']['sources']['Líbano']['status']=='single_reference'
    assert len(tc.similarity_table(out,lambda x:x))==25
    for lang in ('pt','en','es'):
        page=render_html(out,language=lang)
        assert translate(tc.REGION,lang) in page
        with zipfile.ZipFile(export_result(out,tmp_path/lang,language=lang)) as z:
            assert len(z.read('similaridade.csv').splitlines())==26
            assert validate_config(P,json.loads(z.read('modelo.json')))['sources']==S
            assert z.read('ancestralidade.png').startswith(b'\x89PNG')


def test_language_switch_and_regions():
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60).run()
    at.selectbox(key='model_region').select(tc.REGION).run()
    for lang in ('en','es','pt'):
        at.selectbox(key='language').select(lang).run()
        assert not at.exception and at.session_state.sources==S
        assert at.selectbox(key='preset').options==[translate(tc.MODEL,lang)]
    at.selectbox(key='model_region').select('Cone Sul').run()
    assert len(at.selectbox(key='preset').options)==2
    at.selectbox(key='model_region').select('Brasil').run()
    assert not at.exception and len(at.selectbox(key='preset').options)==6


def test_combined_size_and_zip_ceiling(monkeypatch):
    import ancestralidade as aa
    assert aa.MAX_RAW_BYTES==64_000_000
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
        z.writestr('sample.txt','X'*2048)
    assert len(unpack_raw(buf.getvalue(),'sample.zip'))==2048
    monkeypatch.setattr(aa,'MAX_RAW_BYTES',1024)
    with pytest.raises(ValueError,match='descompactado'):
        unpack_raw(buf.getvalue(),'sample.zip')
