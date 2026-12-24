"""Modern Portuguese references are supplemental only within the Brazil presets."""
from copy import deepcopy
import hashlib
from pathlib import Path

import numpy as np
from streamlit.testing.v1 import AppTest

import perfis as pf
import nomes
from i18n import translate
from ancestralidade import Panel, BRAZIL_RECENT, BRAZIL_NO_RECENT, VERSION
from modelos import validate_config
from scripts.build_portugal import code_pair
from similaridade import candidate_groups, compute_similarity

ROOT = Path(__file__).resolve().parents[1]
P = Panel(ROOT/'referencias')
PT = pf.PORTUGAL


def without_pt(sources):
    old = deepcopy(sources)
    old[0]['populations'].remove(PT)
    assert old[0].pop('optional_populations') == [PT]
    return old


def test_chip_alignment_and_observed_counts():
    row = dict(Chr='1', MapInfo='1018704', GenomeBuild='37.1', Intensity_Only='0',
               SNP='[T/C]', RefStrand='-')
    assert code_pair(row, (1, 1018704, 'A', 'G')) == 'direct'
    assert code_pair(row, (1, 1018704, 'G', 'A')) == 'swapped'
    assert code_pair(row, (1, 1018704, 'T', 'C')) == 'mismatch'
    assert code_pair(row, (1, 1018705, 'A', 'G')) == 'position'
    assert code_pair(dict(row, SNP='[A/T]'), (1, 1018704, 'A', 'T')) == 'ambiguous'
    assert code_pair(dict(row, Intensity_Only='1'), (1, 1018704, 'A', 'G')) == 'intensity_only'
    entry = P.catalog_by_id[PT]
    assert entry['country'] == entry['label'] == 'Portugal' and entry['n'] == 10
    ac, called = [P.z[k][:, P.index[PT]] for k in ('ac','called')]
    assert np.all(ac <= 2*called) and set(called) == {0,8,9,10}
    assert np.count_nonzero(called) == 14122 and called.sum() == 141177
    assert set(P.z['chr'][called > 0]) == set(range(1,23))
    raw = np.column_stack([ac, called]).astype('uint8').tobytes()
    assert hashlib.sha256(raw).hexdigest() == P.manifest['portugal']['data_sha256']


def test_brazil_profiles_migration_and_coverage():
    seen = 0
    for name, sources in P.models.items():
        if sources[0]['label'] != 'Península Ibérica':
            assert all(PT not in s['populations'] for s in sources)
            assert 'Portugal' not in dict(candidate_groups(P, sources, 0))
            continue
        for profile in pf.PROFILES:
            seen += 1
            new, sizes = pf.profile_sources(P, name, profile)
            old = without_pt(new)
            view = pf.analysis_panel(P, new, sample_sizes=sizes, profile=profile)
            for version in ('1.48.0','1.48.1'):
                cfg = dict(sources=old, version=version, profile=profile, sample_sizes=sizes)
                assert validate_config(P,cfg)['sources'] == new
                assert validate_config(P,dict(cfg,profile='custom'))['sources'] == old
            assert validate_config(P,dict(sources=old,version=VERSION))['sources'] == old
            freq, cov, refs = view.frequencies(new)
            orig, prior_cov, _ = view.frequencies(old)
            np.testing.assert_array_equal(cov, prior_cov)
            np.testing.assert_array_equal(freq[:,1:], orig[:,1:])
            missing = P.z['called'][:, P.index[PT]] == 0
            np.testing.assert_allclose(freq[missing,0], orig[missing,0], atol=1e-14)
            assert np.count_nonzero(np.abs(freq[:,0]-orig[:,0]) > 1e-8) > 13000
            assert refs[0]['balance_groups'][-1]['weight'] <= 4
            assert refs[0]['population_details'][-1]['id'] == PT
    assert seen == 24
    manual = without_pt(P.models[BRAZIL_RECENT])
    manual[0]['populations'].pop()
    assert validate_config(P,dict(sources=manual,version='1.48.1'))['sources'] == manual


def test_comparable_depth_and_no_ranking_without_portuguese_coverage():
    s = P.models[BRAZIL_RECENT][:2]
    f, cov, _ = P.frequencies(s)
    pt = P.z['called'][:,P.index[PT]]
    for present in (True, False):
        ids = np.flatnonzero((cov >= .8).all(1) & ((pt>0)==present))[:2000]
        ctx = np.full((len(ids),2,2), .25)
        info = compute_similarity(P,s,ids,np.arange(len(ids))%3,f[ids],ctx,.8)['sources'][s[0]['label']]
        assert info['status'] == 'ranked'
        record = next(c for c in info['candidates'] if c['label']=='Portugal')
        if present:
            assert info['basis']=='matched_allele_depth_expected_log_likelihood'
            assert 'log_likelihood_per_effective_snp' in record
            assert info['max_alleles_per_locus'] <= 8
        else:
            assert record['reason']=='insufficient_coverage' and record['covered_snps']==0
            assert 'log_likelihood_per_effective_snp' not in record


def test_brazil_profile_selector_and_translations():
    at = AppTest.from_file(str(ROOT/'app.py'), default_timeout=90).run()
    assert at.session_state.preset == BRAZIL_NO_RECENT
    at.selectbox(key='profile_choice').select('peninsular').run()
    for lang in ('pt','en','es'):
        at.selectbox(key='language').select(lang).run()
        assert not at.exception and not at.error
        assert translate(nomes.BR_PROFILES['peninsular'],lang) in at.selectbox(key='profile_choice').options
        assert any(c.value==translate(nomes.PORTUGAL_NOTE,lang) for c in at.caption)
        assert at.session_state.sources[0]['populations'][-1] == PT
    at.selectbox(key='model_region').select('Cone Sul').run()
    assert not at.exception and PT not in at.session_state.sources[0]['populations']
    assert translate(nomes.PROFILES['peninsular'],'es') in at.selectbox(key='profile_choice').options
