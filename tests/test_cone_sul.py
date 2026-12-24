from _reference_revision_expectations import expected_iberian_split
import json
from copy import deepcopy
from pathlib import Path
import numpy as np
from ancestralidade import Panel, VERSION, analyze, simulated_raw, render_html
from cone_sul import (CONE_SUL_COLONIAL,CONE_SUL_MODERN,MODERN_IMMIGRANT_POOLS,CONE_SUL_NATIVE_LABEL,CONE_SUL_NATIVE,
    CONE_SUL_IBERIAN_LABEL,CONE_SUL_INSULAR_LABEL,transversion_mask)
from modelos import validate_config, config_bytes
from similaridade import similarity_items, SPAIN_REGIONS, candidate_groups
from i18n import translate

ROOT=Path(__file__).resolve().parents[1]

def test_recipe_counts_provenance_and_previous_models():
    p=Panel(ROOT/'referencias');s=p.models[CONE_SUL_COLONIAL]
    assert len(p.models)==13
    previous=json.loads((p.folder/'modelo_v1340_historico.json').read_text())['models']
    for recipe in previous.values():
        next(x for x in recipe if x['label']=='Golfo da Guiné')['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
    assert {k:v for k,v in p.models.items() if k not in (CONE_SUL_COLONIAL,CONE_SUL_MODERN,'Turquia e Cáucaso — Referências modernas','Caríbe — Modelo Colonial Padrão','Caríbe — Modelo Moderno (Imigrantes Controlados)','Dominicano','Dominicano - Descendente de Ibéricos Recentes (Criollo)')}=={k:expected_iberian_split(v) for k,v in previous.items()}
    assert p.validate_sources(s)==s
    assert validate_config(p,json.loads(config_bytes(validate_config(p,dict(version=VERSION,sources=s)))))['sources']==s
    g={x['label']:x for x in s}
    assert g[CONE_SUL_NATIVE_LABEL]['populations']==CONE_SUL_NATIVE
    assert g[CONE_SUL_NATIVE_LABEL]['optional_populations']==[CONE_SUL_NATIVE[-1]]
    assert [p.catalog_by_id[k]['n'] for k in CONE_SUL_NATIVE]==[5,5,1]
    assert all(p.catalog_by_id[k]['ploidy']==1 for k in CONE_SUL_NATIVE)
    sizes=lambda xs:sum(p.catalog_by_id[k]['n'] for k in xs['populations'])
    assert sizes(g[CONE_SUL_IBERIAN_LABEL])==37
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
    assert {c['label'] for c in g[CONE_SUL_IBERIAN_LABEL]['candidates']}=={label for _,label in SPAIN_REGIONS}
    assert all(c['label']!='Espanha' for c in g[CONE_SUL_IBERIAN_LABEL]['candidates'])
    assert len(similarity_items(out,{'source':CONE_SUL_IBERIAN_LABEL}))<=3
    uruguay=next(c for c in g[CONE_SUL_NATIVE_LABEL]['candidates'] if c['populations']==[CONE_SUL_NATIVE[-1]])
    assert uruguay['tier']=='neutral' and uruguay['reason']=='small_reference'
    assert all(len(similarity_items(out,row))<=3 for row in out['rows'])
    fake={'similarity':{'sources':{'test':{'status':'ranked','candidates':[dict(label=str(i),tier='neutral') for i in range(8)]}}}}
    assert len(similarity_items(fake,{'source':'test'}))==3
    assert 'yAdmixture' in render_html(out,show_references=False)

def test_streamlit_model_selection():
    from streamlit.testing.v1 import AppTest
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
    assert at.selectbox(key='model_region').options==['Brasil','Cone Sul','Turquia e Cáucaso','Caribe']
    assert len(at.selectbox(key='preset').options)==6
    at.selectbox(key='model_region').select('Cone Sul').run()
    assert at.selectbox(key='preset').options==[translate(k) for k in (CONE_SUL_COLONIAL,CONE_SUL_MODERN)]
    assert not at.exception
    p=Panel(ROOT/'referencias')
    assert at.session_state.sources==p.models[CONE_SUL_COLONIAL]

def test_modern_preserves_colonial_and_balances_immigrant_groups():
    p=Panel(ROOT/'referencias')
    old=json.loads((p.folder/'modelo_v1350_historico.json').read_text())['models']
    for recipe in old.values():
        next(x for x in recipe if x['label']=='Golfo da Guiné')['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
    assert {k:v for k,v in p.models.items() if k not in (CONE_SUL_MODERN,'Turquia e Cáucaso — Referências modernas','Caríbe — Modelo Colonial Padrão','Caríbe — Modelo Moderno (Imigrantes Controlados)','Dominicano','Dominicano - Descendente de Ibéricos Recentes (Criollo)')}=={k:expected_iberian_split(v) for k,v in old.items()}
    s=p.models[CONE_SUL_MODERN]
    assert p.validate_sources(s)==s
    assert validate_config(p,json.loads(config_bytes(validate_config(p,dict(version=VERSION,sources=s)))))['sources']==s
    assert [x for x in s if x['label'] not in MODERN_IMMIGRANT_POOLS]==p.models[CONE_SUL_COLONIAL]
    immigrant=[x for x in s if x['label'] in MODERN_IMMIGRANT_POOLS]
    assert len(immigrant)==4
    assert all(x['label']!='França' for x in s)
    n=lambda src:sum(p.catalog_by_id[k]['n'] for k in src['populations'])
    iberic=sum(n(x) for x in s if x['label'] in (CONE_SUL_IBERIAN_LABEL,CONE_SUL_INSULAR_LABEL))
    assert iberic==46
    assert [n(x) for x in immigrant]==[6,4,4,4]
    germany=next(x for x in immigrant if x['label']=='Alemanha & Europa Central')
    assert germany['populations']==['German_Controlled4_GSE73996'] and 'optional_populations' not in germany
    assert all(n(x)<=iberic//4 for x in immigrant)
    for lang in ['en','es']: assert translate(CONE_SUL_MODERN,lang)!=CONE_SUL_MODERN
    for child,parent in [('ConeSul_ItalianCampania3','Italian_Campania.HO'),('ConeSul_Czech1','Czech_Restricted2.HO')]:
        assert p.catalog_by_id[child]['subset_of']==parent
        child_i,parent_i=p.index[child],p.index[parent]
        assert np.all(p.z['ac'][:,child_i]<=p.z['ac'][:,parent_i])
        assert np.all(p.z['called'][:,child_i]<=p.z['called'][:,parent_i])

def test_modern_analysis_and_interface():
    from streamlit.testing.v1 import AppTest
    p=Panel(ROOT/'referencias')
    s=p.models[CONE_SUL_MODERN]
    out=analyze(p,simulated_raw(p),s)
    assert abs(sum(r['percent'] for r in out['rows'])-100)<1e-6
    assert len(out['rows'])==15
    assert out['qc']['n_snps']==3462
    assert out['qc']['transitions']>0 and out['qc']['min_transition_native_coverage']==1
    strict=analyze(p,simulated_raw(p),s,snp_mode='transversions')
    assert strict['qc']['analyzed_loci_sha256']==out['qc']['transversion_loci_sha256']
    assert out['qc']['n_snps']>strict['qc']['n_snps']
    assert out['qc']['n_chromosomes']==22
    assert {c['label'] for c in out['similarity']['sources']['Península Itálica & Mediterrâneo']['candidates']}=={'Lombardia','Campânia'}
    assert all(len(similarity_items(out,row))<=3 for row in out['rows'])
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
    at.selectbox(key='model_region').select('Cone Sul').run()
    at.selectbox(key='preset').select(CONE_SUL_MODERN).run()
    assert not at.exception and at.session_state.sources==s
    at.selectbox(key='preset').select(CONE_SUL_COLONIAL).run()
    assert not at.exception and at.session_state.sources==p.models[CONE_SUL_COLONIAL]
