import json
from copy import deepcopy
from pathlib import Path
import numpy as np
from ancestralidade import Panel, VERSION, analyze, simulated_raw, render_html
from cone_sul import (CONE_SUL_COLONIAL,CONE_SUL_NATIVE_LABEL,CONE_SUL_NATIVE,
    CONE_SUL_IBERIAN_LABEL,CONE_SUL_INSULAR_LABEL,transversion_mask)
from modelos import validate_config, config_bytes
from similaridade import similarity_items
from i18n import translate

ROOT=Path(__file__).resolve().parents[1]

def test_recipe_counts_provenance_and_previous_models():
    p=Panel(ROOT/'referencias');s=p.models[CONE_SUL_COLONIAL]
    assert len(p.models)==7
    previous=json.loads((p.folder/'modelo_v1340_historico.json').read_text())['models']
    assert {k:v for k,v in p.models.items() if k!=CONE_SUL_COLONIAL}==previous
    assert p.validate_sources(s)==s
    assert validate_config(p,json.loads(config_bytes(validate_config(p,dict(version=VERSION,sources=s)))))['sources']==s
    g={x['label']:x for x in s}
    assert g[CONE_SUL_NATIVE_LABEL]['populations']==CONE_SUL_NATIVE
    assert g[CONE_SUL_NATIVE_LABEL]['optional_populations']==[CONE_SUL_NATIVE[-1]]
    assert [p.catalog_by_id[k]['n'] for k in CONE_SUL_NATIVE]==[5,5,1]
    assert all(p.catalog_by_id[k]['ploidy']==1 for k in CONE_SUL_NATIVE)
    sizes=lambda xs:sum(p.catalog_by_id[k]['n'] for k in xs['populations'])
    assert sizes(g[CONE_SUL_IBERIAN_LABEL])==18
    assert sizes(g[CONE_SUL_INSULAR_LABEL])==9
    assert sizes(g['Norte da África'])==10
    assert sizes(g['Judeu Sefardita — MENA & Europa'])==4
    base={x['label']:x for x in next(iter(previous.values()))}
    for src in s:
        if src['section']=='Subsaariano': assert sizes(src)<sizes(base[src['label']])
    for lang in ['en','es']: assert translate(CONE_SUL_COLONIAL,lang)!=CONE_SUL_COLONIAL

def test_pseudohaploid_alleles_and_coverage():
    p=Panel(ROOT/'referencias');s=p.models[CONE_SUL_COLONIAL]
    P,cov,_=p.frequencies(s)
    j=next(i for i,x in enumerate(s) if x['label']==CONE_SUL_NATIVE_LABEL)
    cols=[p.index[k] for k in CONE_SUL_NATIVE]
    counts=p.z['ac'][:,cols].sum(1)/2
    called=p.z['called'][:,cols].sum(1)
    np.testing.assert_allclose(P[:,j],(counts+.5)/(called+1))
    np.testing.assert_allclose(cov[:,j],p.z['called'][:,cols[:2]].sum(1)/10)
    eligible=(cov>=.8).all(1)&transversion_mask(p.z)&(p.z['map_morgans']>0)
    assert eligible.sum()>2000
    assert len(set(p.z['chr'][eligible]))==22

def test_hmm_and_report_cap():
    p=Panel(ROOT/'referencias');s=deepcopy(p.models[CONE_SUL_COLONIAL])
    out=analyze(p,simulated_raw(p),s)
    assert abs(sum(r['percent'] for r in out['rows'])-100)<1e-6
    assert out['qc']['n_snps']>=200
    g=out['similarity']['sources']
    assert {c['label'] for c in g[CONE_SUL_IBERIAN_LABEL]['candidates']}=={'Espanha','Andaluzia','Galícia'}
    uruguay=next(c for c in g[CONE_SUL_NATIVE_LABEL]['candidates'] if c['populations']==[CONE_SUL_NATIVE[-1]])
    assert uruguay['tier']=='neutral' and uruguay['reason']=='small_reference'
    assert all(len(similarity_items(out,row))<=3 for row in out['rows'])
    fake={'similarity':{'sources':{'test':{'status':'ranked','candidates':[dict(label=str(i),tier='neutral') for i in range(8)]}}}}
    assert len(similarity_items(fake,{'source':'test'}))==3
    assert 'yAdmixture' in render_html(out,show_references=False)

def test_streamlit_model_selection():
    from streamlit.testing.v1 import AppTest
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
    at.selectbox(key='preset').select(CONE_SUL_COLONIAL).run()
    assert not at.exception
    p=Panel(ROOT/'referencias')
    assert at.session_state.sources==p.models[CONE_SUL_COLONIAL]
