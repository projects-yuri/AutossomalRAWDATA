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


@pytest.mark.parametrize('name,base,n',[(cb.COLONIAL,CONE_SUL_COLONIAL,113),(cb.MODERN,CONE_SUL_MODERN,127)])
def test_exact_composition(name,base,n):
    recipe=P.models[name]
    assert validate_config(P,dict(version=VERSION,sources=recipe))['sources']==recipe
    expected=[s for s in P.models[base] if s['label'] not in
              (CONE_SUL_NATIVE_LABEL,'Judeu Ashkenazi','Judeu Sefardita — MENA & Europa')]
    assert recipe[:-2]==expected
    assert recipe[-2:]==[source(cb.NATIVE,list(cb.ISLANDS),'Indígena americano'),
                          source(cb.JEWISH_LABEL,[cb.SEPHARDIC],cb.JEWISH_SECTION)]
    ids=[i for s in recipe for i in s['populations']]
    assert sum(P.catalog_by_id[i]['n'] for i in ids)==n
    assert not any('Ashkenazi' in i for i in ids)
    assert [i for i in ids if 'Jew' in i or 'Sephardic' in i]==[cb.SEPHARDIC]
    north=next(s for s in recipe if s['label']==cb.NORTH_AFRICA)
    assert north['populations']==['ConeSul_Moroccan4','Mozabite_Controlled3.HO','Algerian_Controlled3.HO']
    assert [P.catalog_by_id[i]['n'] for i in north['populations']]==[4,3,3]
    assert north['optional_populations']==north['populations'][1:]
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


def synthetic(recipe,seed,native=.25,north=0.):
    probs,_,_=P.frequencies(recipe)
    labels=[s['label'] for s in recipe]
    f=(probs[:,0]*(.75-native-north)+probs[:,labels.index('Golfo da Guiné')]*.25+
       north*probs[:,labels.index(cb.NORTH_AFRICA)]+native*probs[:,-2])
    g=np.random.default_rng(seed).binomial(2,f)
    z=P.z
    return ('# build 37\n'+'\n'.join(f'{rs}\t{ch}\t{pos}\t'+str(a)*int(d)+str(b)*int(2-d)
            for rs,ch,pos,a,b,d in zip(z['rsid'],z['chr'],z['pos'],z['a1'],z['a2'],g))).encode()


@pytest.mark.parametrize('name',cb.GENERAL_PRESETS)
def test_ranking_and_exports(name,tmp_path):
    recipe=P.models[name]
    before=deepcopy(recipe)
    out=analyze(P,synthetic(recipe,56),recipe,name='Simulação')
    assert recipe==before and out['optimizer']['converged']
    assert sum(r['percent'] for r in out['rows'])==pytest.approx(100)
    assert out['qc']['n_chromosomes']==22 and out['qc']['n_snps']>=500
    assert cb.EXPANDED_NOTE in out['warnings'] and not any('Uruguai' in w for w in out['warnings'])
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
        assert not any(key in page for key in ('Uruguai','Uruguay','Ashkenazi','MENA'))
        with zipfile.ZipFile(export_result(out,tmp_path/lang,lang)) as z:
            assert not z.testzip()
            assert validate_config(P,json.loads(z.read('modelo.json')))['sources']==recipe
            assert z.read('ancestralidade.png').startswith(b'\x89PNG')
            assert translate(cb.NATIVE,lang) in z.read('similaridade.csv').decode()
            assert json.loads(z.read('resultado.json'))['rows']==out['rows']


@pytest.mark.parametrize('seed,visible',[(56,False),(57,True)])
def test_weak_signal_keeps_estimate_and_adds_warning(seed,visible):
    from unittest.mock import patch
    recipe=P.models[cb.MODERN]
    raw=synthetic(recipe,seed)
    out=analyze(P,raw,recipe,snp_mode=cb.STRICT)
    with patch.object(cb,'compare_sephardic',return_value=None):
        original=analyze(P,raw,recipe,snp_mode=cb.STRICT)
    assert original['rows']==out['rows']
    assert out['qc']['sephardic_control']['status']=='weak'
    estimate=next(r['percent'] for r in out['rows'] if r['source']==cb.JEWISH_LABEL)
    assert (estimate>=.01)==visible
    assert (cb.WEAK_NOTE in out['warnings'])==visible
    assert similarity_items(out,{'source':cb.JEWISH_LABEL})==[(cb.WEAK,'neutral')]
    assert (cb.WEAK in render_html(out,show_references=False))==visible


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
    assert at.session_state.result['qc']['sephardic_control']['status'] in ('weak','favored')
    assert at.session_state.result['qc']['transitions']>0
    assert all(r.key!='caribe_snp_mode' for r in at.radio)
    assert json.loads(at.session_state.downloads['modelo.json'])['snp_mode']==cb.EXPANDED
    at.selectbox(key='model_region').select('Cone Sul').run()
    assert at.session_state.result is None and at.session_state.sources==P.models[CONE_SUL_COLONIAL]


@pytest.mark.parametrize('name,total,anchors',[(cb.COLONIAL,8228,1640),(cb.MODERN,2916,567)])
def test_caribbean_expansion(name,total,anchors):
    recipe=P.models[name]
    raw=synthetic(recipe,56,north=.15)
    strict=analyze(P,raw,recipe,snp_mode=cb.STRICT)
    expanded=analyze(P,raw,recipe)
    qc=expanded['qc']
    assert qc['snp_mode']==cb.EXPANDED and qc['n_snps']==total
    assert qc['transversions']==strict['qc']['n_snps']==anchors
    assert qc['transitions']==total-anchors
    assert qc['transversion_loci_sha256']==strict['qc']['analyzed_loci_sha256']
    assert qc['min_transition_native_coverage']==.9
    for result in (strict,expanded):
        north=result['similarity']['sources'][cb.NORTH_AFRICA]
        assert north['status']=='ranked' and len(north['candidates'])==3
        assert north['max_alleles_per_locus']==6
        assert result['qc']['n_chromosomes']==22


def test_priority_and_coverage():
    from types import SimpleNamespace
    mock=SimpleNamespace(z=dict(a1=np.array(list('ACGTAA')),a2=np.array(list('GTACCG'))))
    cov=np.array([[21/23],[.9],[20/23],[1.],[1.],[.89]])
    recipe=[P.models[cb.COLONIAL][-2]]
    assert cb.transition_filter(mock,np.arange(6),recipe,cov).tolist()==[True,True,False,True,False,False]
    chosen=cb.thin_with_priority([1,1,1,1,1,1,2,2],[1,2,3,4,5,6,1,2],
                                  np.array([0,1,0,0,0,1,0,0],dtype=bool),2)
    assert chosen.tolist()==[1,3,5,6]


@pytest.mark.parametrize('name',cb.GENERAL_PRESETS)
def test_migration_and_scope(name):
    recipe=deepcopy(P.models[name])
    previous=deepcopy([s for s in P.previous_models[name] if s['label']!=cb.NORTH_AFRICA])
    config=dict(version='1.43.0',sources=previous)
    assert validate_config(P,config)['sources']==recipe
    previous[0]['label']='Personalizado'
    assert validate_config(P,config)['sources']==previous
    with pytest.raises(ValueError,match=cb.MODE_ERROR):
        validate_config(P,dict(config,snp_mode='invalid'))
    native=next(s for s in P.models[CONE_SUL_COLONIAL] if s['label']==CONE_SUL_NATIVE_LABEL)
    assert not cb.can_expand(recipe+[native])
    recipe[-2]['populations'].pop()
    assert not cb.can_expand(recipe)
    for other,sources in P.models.items():
        if other not in cb.PRESETS:
            assert not cb.can_expand(sources)
            with pytest.raises(ValueError,match=cb.MODE_ERROR):
                cb.resolve_mode(sources,cb.EXPANDED)


def test_dominican_exact_sources_and_coverage():
    recipe=P.models[cb.DOMINICAN]
    base=P.models[cb.COLONIAL]
    assert len(recipe)==9 and recipe[0]['populations']==base[0]['populations']
    assert recipe[0]['label']==cb.DOM_MAINLAND
    assert recipe[2:6]==base[2:6]
    assert [s['label'] for s in recipe if s['section']=='Subsaariano']==[
        'Golfo da Guiné','Senegâmbia & Mandingas','Bantos Ocidentais','Bantos Orientais']
    ids=[k for s in recipe for k in s['populations']]
    assert set(ids).isdisjoint({'ConeSul_Mbuti3','ConeSul_Juhoan2','IBS_CanaryIslands.HO',cb.SEPHARDIC})
    insular=recipe[1]['populations']
    assert insular==list(cb.INSULAR_SUBSETS)
    assert recipe[1]['optional_populations']==list(cb.DOM_CANARIES)
    assert [P.catalog_by_id[k]['n'] for k in insular]==[2,2,1,1,2,2,1,2,2]
    assert sum(P.catalog_by_id[k]['n'] for k in insular)==15
    assert len({P.catalog_by_id[k]['selected_ids_sha256'] for k in insular})==9
    old=deepcopy(P.previous_models[cb.DOMINICAN])
    old[1]['populations']=['Spanish_Baleares.HO','Spanish_Menorca.HO',*cb.CANARIES]
    old[1]['optional_populations']=list(cb.CANARIES)
    assert [P.catalog_by_id[k]['subset_of'] for k in insular]==old[1]['populations']
    assert validate_config(P,dict(version='1.45.0',sources=old))['sources']==recipe
    old[0]['label']='Personalizado'
    assert validate_config(P,dict(version='1.45.0',sources=old))['sources']==old
    for k in insular:
        with pytest.raises(ValueError,match='subamostra'):
            P.validate_sources(recipe+[source('Extra',[P.catalog_by_id[k]['subset_of']],'Europeu')])
    assert recipe[-3]==source(cb.NORTH_AFRICA,[cb.DOM_MOROCCO,cb.DOM_ALGERIA],'Ásia Ocidental e Norte da África')
    assert recipe[-2]==source(cb.DOM_NATIVE,[cb.DOM_ISLAND],'Indígena americano')
    assert recipe[-1]==source(cb.JEWISH_LABEL,[cb.DOM_JEWISH],cb.JEWISH_SECTION)
    assert P.catalog_by_id[cb.DOM_ISLAND]['n']==5 and P.catalog_by_id[cb.DOM_ISLAND]['latest_date_ce']<1492
    for pop in cb.DOM_REFS:
        assert P.catalog_by_id[pop]['n']==1
        assert P.z['called'][:,P.index[pop]].max()==1
        with pytest.raises(ValueError,match='subamostra'):
            P.validate_sources(recipe+[source('Extra',[P.catalog_by_id[pop]['subset_of']],'Europeu')])
    frequencies,cov,_=P.frequencies(recipe)
    base_cols=[P.index[k] for k in recipe[1]['populations'][:2]]
    island_cols=[P.index[k] for k in cb.DOM_CANARIES]
    recorded=P.z['called'][:,island_cols].sum(1)
    assert (recorded>=9).sum()==4291
    np.testing.assert_allclose(cov[:,1],P.z['called'][:,base_cols].sum(1)/4)
    cols=base_cols+island_cols
    called=P.z['called'][:,cols]
    used=called>=np.array([0,0,1,1,2,2,1,2,2])
    ac=np.where(used,P.z['ac'][:,cols],0).sum(1)
    n=np.where(used,called,0).sum(1)
    np.testing.assert_allclose(frequencies[:,1],(ac+.5)/(2*n+1))
    mask=cb.transition_filter(P,np.arange(len(cov)),recipe,cov)
    assert mask.any() and (P.z['called'][mask,P.index[cb.DOM_ISLAND]]==5).all()
    for k,s in P.models.items():
        if k!=cb.DOMINICAN:
            assert validate_config(P,dict(version='1.44.0',sources=s))['sources']==s


def test_dominican_export_and_model_selector(tmp_path):
    recipe=P.models[cb.DOMINICAN]
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=100).run()
    at.selectbox(key='model_region').select(cb.REGION).run()
    at.selectbox(key='preset').select(cb.DOMINICAN).run()
    for lang in ('en','es','pt'):
        at.selectbox(key='language').select(lang).run()
        assert not at.exception and not at.error and at.session_state.sources==recipe
        assert at.selectbox(key='preset').options[-2:]==[translate(n,lang) for n in (cb.DOMINICAN,cb.CRIOLLO)]
        assert any(translate(cb.DOM_NOTE,lang)==v.value for v in at.info)
        assert any(translate('Ibérico Insular',lang)+' · 15 ' in v.label for v in at.expander)
    raw=synthetic(recipe,56,native=.15,north=.08)
    at.file_uploader(key='raw_upload_0').set_value(('demo.txt',raw,'text/plain')).run()
    next(b for b in at.button if b.label=='Analisar DNA').click().run()
    assert not at.exception and not at.error
    result=at.session_state.result
    strict=analyze(P,raw,recipe,snp_mode=cb.STRICT)
    assert result['qc']['transversion_loci_sha256']==strict['qc']['analyzed_loci_sha256']
    assert result['qc']['n_snps']==10611 and strict['qc']['n_snps']==2068
    assert result['qc']['n_chromosomes']==22
    assert result['qc']['canary_snps']==2020 and strict['qc']['canary_snps']==439
    assert result['qc']['sephardic_control']['source']==cb.JEWISH_LABEL
    assert sum(r['percent'] for r in result['rows'])==pytest.approx(100)
    assert result['qc']['reference_metrics'][1]['populations'][2]['covered_snps']==2020
    sim=result['similarity']['sources']
    assert sim[cb.DOM_NATIVE]['status']==sim[cb.JEWISH_LABEL]['status']=='single_reference'
    assert sim[cb.NORTH_AFRICA]['status']=='ranked'
    assert {c['label']:c['n'] for c in sim[cb.NORTH_AFRICA]['candidates']}=={'Marrocos':3,'Argélia':2}
    assert sim[cb.NORTH_AFRICA]['max_alleles_per_locus']==4
    assert len(sim[cb.DOM_MAINLAND]['candidates'])==11
    assert len(sim['Ibérico Insular']['candidates'])==9
    for lang in ('pt','en','es'):
        page=render_html(result,lang)
        assert translate(cb.DOM_NATIVE,lang) in page
        assert translate('Ásia Ocidental e Norte da África',lang) in page
        assert all(translate(k,lang) in page for k in ('Marrocos','Argélia'))
        with zipfile.ZipFile(export_result(result,tmp_path/lang,lang)) as z:
            assert validate_config(P,json.loads(z.read('modelo.json')))['sources']==recipe
            assert z.read('ancestralidade.png').startswith(b'\x89PNG')
            assert translate('Referência judaica',lang) in z.read('similaridade.csv').decode()
            docs=page+' '.join(z.read(k).decode() for k in z.namelist() if not k.endswith('.png'))
            assert not any(v in docs for v in ('Turquia','Turkey','Turquía','Turkish','Ashkenazi','Mbuti','Juhoan','Mozabite','Caribe_Cuba'))
    at.selectbox(key='preset').select(cb.COLONIAL).run()
    assert at.session_state.result is None and at.session_state.sources==P.models[cb.COLONIAL]


def test_criollo_sources_and_merged_sections():
    s=P.models[cb.CRIOLLO]
    dom=P.models[cb.DOMINICAN]
    assert s[-3:]==dom[-3:]
    assert set(s[0]['populations'])==set(dom[0]['populations'])|{'Spanish_Cantabria.HO','Spanish_Castilla_y_Leon.HO'}
    def size(row):
        return sum(P.catalog_by_id[k]['n'] for k in row['populations'])
    assert [size(row) for row in s]==[46,11,9,2,7,3,2,5,1]
    assert s[1]['populations']==[*cb.DOM_BALEARIC,*cb.CRI_CANARIES]
    assert s[1]['optional_populations']==list(cb.CRI_CANARIES)
    assert len(cb.CRI_CANARIES)==7 and all(P.catalog_by_id[k]['n']==1 for k in cb.CRI_CANARIES)
    for k,old in zip(cb.CRI_CANARIES,cb.DOM_CANARIES):
        assert k==old or P.catalog_by_id[k]['subset_of']==old
    for parent,k in cb.CRI_AFRICA.items():
        assert P.catalog_by_id[k]['subset_of']==parent
        with pytest.raises(ValueError,match='subamostra'):
            P.validate_sources(s+[source('Extra',[parent],'Subsaariano')])
    for name in cb.PRESETS:
        recipe=P.models[name]
        labels=[row['label'] for row in recipe if row['section']=='Ásia Ocidental e Norte da África']
        assert labels==[cb.NORTH_AFRICA,cb.JEWISH_LABEL]
        if name!=cb.CRIOLLO:
            old=deepcopy(P.previous_models[name])
            old[-1]['section']='Diáspora judaica'
            assert validate_config(P,dict(version='1.45.1',sources=old))['sources']==recipe


def test_criollo_ui_and_similarity():
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=100).run()
    at.selectbox(key='model_region').select(cb.REGION).run()
    at.selectbox(key='preset').select(cb.CRIOLLO).run()
    recipe=P.models[cb.CRIOLLO]
    for lang in ('en','es','pt'):
        at.selectbox(key='language').select(lang).run()
        assert not at.exception and at.session_state.sources==recipe
        assert any(translate('Ibérico Insular',lang)+' · 11 ' in v.label for v in at.expander)
        assert any(translate(cb.CRI_NOTE,lang)==v.value for v in at.info)
    raw=synthetic(recipe,56,native=.15,north=.12)
    at.file_uploader(key='raw_upload_0').set_value(('demo.txt',raw,'text/plain')).run()
    next(b for b in at.button if b.label=='Analisar DNA').click().run()
    assert not at.exception and not at.error
    r=at.session_state.result
    assert r['qc']['snp_mode']==cb.EXPANDED and r['qc']['canary_snps']>0
    assert r['qc']['reference_metrics'][-3]['selected_individuals']==2
    idx=r['similarity']['sources']
    ins=idx['Ibérico Insular']
    expected={'Canárias — '+k.removeprefix('Canary2018_').replace('_',' '):1 for k in cb.CANARIES}
    assert {c['label']:c['n'] for c in ins['candidates']}==dict(expected,Baleares=2,Menorca=2)
    assert sum(bool(c.get('singleton_island')) for c in ins['candidates'])==7
    assert all(c.get('reason')!='small_reference' for c in ins['candidates'])
    if ins['status']=='ranked':
        assert ins['max_alleles_per_locus']==2
    assert idx[cb.NORTH_AFRICA]['status']=='ranked'
    assert {c['excluded_from_comparison'][0] for c in idx[cb.NORTH_AFRICA]['candidates']}=={cb.DOM_MOROCCO,cb.DOM_ALGERIA}
    assert 'Diáspora judaica' not in render_html(r)
    assert json.loads(at.session_state.downloads['modelo.json'])['sources']==recipe
    assert sum(row['percent'] for row in r['rows'])==pytest.approx(100)


def test_iberian_presets_and_previous_custom_models():
    assert len(P.models)==13
    for name,current in P.models.items():
        previous=P.previous_models[name]
        assert validate_config(P,dict(version='1.46.0',sources=previous))['sources']==current
        if name.startswith('Turquia'):
            assert current==previous
            continue
        assert current[1:]==previous[1:]
        assert set(current[0]['populations'])>set(previous[0]['populations'])
        assert [translate(s['label'],'en') for s in current[:2]]==['Peninsular Iberian','Insular Iberian']
        custom=deepcopy(previous)
        custom[0]['populations'].pop()
        assert validate_config(P,dict(version='1.46.0',sources=custom))['sources']==custom
    extra=P.catalog_by_id['IberiaV66_LeonExtra']
    assert extra['n']==1 and extra['shared_calls']==27962 and extra['concordance']>.999
    with pytest.raises(ValueError,match='subamostra'):
        P.validate_sources(P.models[cb.CRIOLLO]+[source('Extra',[extra['subset_of']],'Europeu')])


@pytest.mark.parametrize('name,singletons',[(cb.DOMINICAN,3),(cb.CRIOLLO,7)])
def test_island_names_and_equal_depth_on_supported_loci(name,singletons):
    from similaridade import compute_similarity
    recipe=P.models[name]
    freq,cov,_=P.frequencies(recipe)
    idx=[P.index[k] for k in recipe[1]['populations']]
    ids=np.flatnonzero((cov>=.8).all(1)&(P.z['called'][:,idx]>0).all(1))[:500]
    assert len(ids)==500
    context=np.zeros((len(ids),len(recipe),len(recipe)))
    context[:,1,1]=1
    def compare(n):
        return compute_similarity(P,recipe,ids[:n],np.arange(n)%3,freq[ids[:n]],context[:n],.8)
    label=recipe[1]['label']
    res={'similarity':compare(500)}
    data=res['similarity']['sources'][label]
    assert data['status']=='ranked' and data['max_alleles_per_locus']==2
    assert len(data['candidates'])==9
    assert all('log_likelihood_per_effective_snp' in c for c in data['candidates'])
    assert sum(bool(c.get('singleton_island')) for c in data['candidates'])==singletons
    for c in data['candidates']:
        if c.get('singleton_island'):
            assert 'Canary Islands' in translate(c['label']+' · n=1','en')
    for (text,_),candidate in zip(similarity_items(res,{'source':label}),data['candidates']):
        assert ('n=1' in text)==(candidate['n']==1)
    assert compare(199)['sources'][label]['status']=='insufficient_support'
