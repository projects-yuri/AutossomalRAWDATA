"""Separation, support, and display policy for Brazilian comparisons."""
from copy import deepcopy
from _reference_revision_expectations import expected_iberian_split
import json
from pathlib import Path
import numpy as np

from ancestralidade import Panel, BRAZIL_RECENT, BRAZIL_OUTLIERS, VERSION, render_html
from cone_sul import CONE_SUL_COLONIAL, CONE_SUL_MODERN
from diagnosticos import senegambia_variants
from modelos import validate_config
from similaridade import (candidate_groups, compute_similarity, similarity_items,
                          SPAIN_REGIONS, MIN_COMMON_SNPS)
from i18n import translate

PANEL = Panel(Path(__file__).resolve().parents[1]/'referencias')
NATIVE = 'Indígenas Americanos'


def test_split_migration_and_user_edits():
    old=json.loads((PANEL.folder/'modelo_v1400_historico.json').read_text())['models']
    for name in old:
        sources=PANEL.models[name]
        for version in ('1.39.0','1.40.0'):
            assert validate_config(PANEL,dict(sources=old[name],version=version))['sources']==sources
            custom=deepcopy(old[name])
            custom[0]['populations']=['Spanish_Aragon.HO']
            assert validate_config(PANEL,dict(sources=custom,version=version))['sources']==custom
        assert validate_config(PANEL,dict(sources=old[name],version=VERSION))['sources']==old[name]
        if name in (CONE_SUL_COLONIAL,CONE_SUL_MODERN):
            assert expected_iberian_split(old[name])==sources
            continue
        assert old[name][1:]==sources[2:]
        assert [s['label'] for s in sources[:2]]==['Península Ibérica','Insular Ibérico']
        assert sources[1]['populations']==PANEL.models[CONE_SUL_COLONIAL][1]['populations']
        assert not set(sources[0]['populations']) & set(sources[1]['populations'])
        assert [sum(PANEL.catalog_by_id[p]['n'] for p in s['populations']) for s in sources[:2]]==[
            38 if name==BRAZIL_RECENT else 200,9]
        for _,variant in senegambia_variants(sources):
            PANEL.validate_sources(variant)
    assert len(PANEL.models[BRAZIL_OUTLIERS])==16


def fixture():
    model=PANEL.models[BRAZIL_RECENT]
    sources=deepcopy(model[:2]+[next(s for s in model if s['label']==NATIVE)])
    P,cov,manifest=PANEL.frequencies(sources)
    ok=(cov>=.8).all(1)
    mask=np.all([np.isfinite(PANEL.published_frequencies[x]) for x in sources[2]['frequency_supplements']],0)
    shared=np.flatnonzero(ok & mask)
    sparse=np.flatnonzero(ok & ~mask)
    return sources,P,manifest,shared,sparse


def compare(sources,P,ids,native_mass=.5):
    context=np.zeros((len(ids),3,3))
    context[:,2,2]=native_mass
    context[:,0,0]=context[:,1,1]=(1-native_mass)/2
    g=np.arange(len(ids))%3
    return compute_similarity(PANEL,sources,ids,g,P[ids],context,.8)


def test_published_groups_on_shared_markers_and_island_labels():
    sources,P,manifest,shared,_=fixture()
    sim=compare(sources,P,shared)
    json.dumps(sim,allow_nan=False)
    native=sim['sources'][NATIVE]
    assert native['status']=='ranked' and native['common_snps']==len(shared)
    assert native['basis']=='amazon_published_frequencies'
    assert {r['label']:r['participants'] for r in native['candidates']}=={
        'Tupi-Guarani':21,'Macro-Jê · Kayapó/Xikrin':8,'Karib · Arara':6}
    assert sim['sources']['Insular Ibérico']['status']=='ranked'
    assert {r['label'] for r in sim['sources']['Insular Ibérico']['candidates']}=={'Canárias','Menorca','Baleares'}
    assert {r['label'] for r in sim['sources']['Península Ibérica']['candidates']}=={name for _,name in SPAIN_REGIONS}|{'Portugal'}
    rows=[dict(source=s['label'],section=s['section'],percent=p) for s,p in zip(sources,[60,20,20])]
    result=dict(name='Demo',similarity=sim,rows=rows,reference_manifest=manifest,warnings=[])
    assert all(len(similarity_items(result,r))==3 for r in rows)
    for lang in ('pt','en','es'):
        html=render_html(result,language=lang)
        assert translate('Insular Ibérico',lang) in html
        assert 'Spanish ' not in html and 'Portuguese ' not in html
        assert translate('Tupi-Guarani',lang) in html


def test_low_coverage_and_zero_support_do_not_force_labels():
    sources,P,_,shared,sparse=fixture()
    ids=np.r_[shared[:MIN_COMMON_SNPS-1],sparse[:800]]
    info=compare(sources,P,ids)['sources'][NATIVE]
    assert info['basis']=='genotypes' and info['status']=='ranked'
    assert info['amazon_support']['common_snps']==MIN_COMMON_SNPS-1
    assert {r['label']:r['n'] for r in info['candidates']}=={
        'Tupi · Suruí':8,'Tupi · Karitiana':12,'Piapoco · Colômbia':6}
    assert compare(sources,P,shared,0)['sources'][NATIVE]['status']=='insufficient_support'
    assert compare(sources,P,shared,.01)['sources'][NATIVE]['amazon_support']['effective_snps']<50
    sources[2].pop('frequency_supplements')
    assert compare(sources,P,shared)['sources'][NATIVE]['basis']=='genotypes'


def test_no_cohort_is_reused_as_an_outside_comparison():
    sources,*_=fixture()
    sources.extend([dict(label='Separada',populations=['Piapoco.HO']),
                    dict(label='Regional',populations=['Spanish_Aragon.HO'])])
    assert not any('Piapoco' in name for name,pops in candidate_groups(PANEL,sources,2))
    assert 'Aragão' not in dict(candidate_groups(PANEL,sources,0))
