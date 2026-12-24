"""Reproduce stale selectbox values sent by a tab in another locale."""
from copy import deepcopy
from pathlib import Path
from streamlit.testing.v1 import AppTest

import caribe as cb
import nomes
from ancestralidade import BRAZIL_RECENT
from i18n import LANGUAGES, selection_id, translate

ROOT = Path(__file__).resolve().parents[1]


def submit(at, key, label):
    # select() formats the choice in the current locale. Simulate the browser
    # sending its previous display string instead, before callback execution.
    states = at._tree.get_widget_states()
    widget = next(w for w in states.widgets if w.id == at.selectbox(key=key).id)
    widget.string_value = label
    at._run(states)
    assert not at.exception and not at.error


def test_all_model_labels_are_unique_and_resolvable():
    for model in nomes.WHY:
        for lang in LANGUAGES:
            assert selection_id(translate(model, lang), nomes.WHY) == model
    assert selection_id(None, nomes.WHY) is None
    assert selection_id('Dominican', [BRAZIL_RECENT]) is None
    assert selection_id('same', ['a', 'b'], {'a':'same', 'b':'same'}) is None


def test_translated_and_stale_widget_events():
    at = AppTest.from_file(str(ROOT/'app.py'), default_timeout=75).run()
    submit(at, 'preset', 'Modern — Broad European immigration')
    assert at.session_state.preset == BRAZIL_RECENT
    submit(at, 'model_region', 'Caribbean')
    submit(at, 'preset', 'Dominican')
    assert at.session_state.preset == cb.DOMINICAN
    submit(at, 'preset', translate(cb.CRIOLLO, 'es'))
    assert at.session_state.preset == cb.CRIOLLO
    submit(at, 'profile_choice', translate(nomes.PROFILES['insular'], 'en'))
    assert at.session_state.active_profile == 'insular'
    assert len(at.session_state.sample_sizes) == 8

    def snapshot():
        return deepcopy(tuple(at.session_state[key] for key in (
            'model_region', 'preset', 'active_profile', 'profile_choice',
            'editor_epoch', 'sources', 'sample_sizes', 'weight_caps')))
    before = snapshot()
    for key, label in [('preset', 'removed model'), ('preset', BRAZIL_RECENT),
                       ('model_region', 'unknown region'), ('profile_choice', 'old profile')]:
        submit(at, key, label)
        assert snapshot() == before
        assert any(w.value == nomes.SELECTION_WARNING for w in at.warning)
    submit(at, 'preset', translate(cb.CRIOLLO, 'en'))
    submit(at, 'model_region', 'Caribbean')
    assert snapshot() == before
    submit(at, 'preset', 'Dominican')
    assert at.session_state.preset == cb.DOMINICAN
    assert at.session_state.active_profile == 'base'
    assert not at.session_state.sample_sizes


def test_weighting_replayed_across_languages_after_deploy():
    at = AppTest.from_file(str(ROOT/'app.py'), default_timeout=75).run()
    key = next(w.key for w in at.selectbox if w.key and w.key.startswith('balance_mode_'))
    sources = deepcopy(at.session_state.sources)
    for label, mode in [('By sample size','observed'), ('retired','observed'),
                        ('Automática','balanced'), ('Proporcional a la muestra','observed'),
                        ('Automatic','balanced')]:
        submit(at,key,label)
        assert at.session_state.weighting == mode
        assert at.session_state.sources == sources
    # An already open tab can also carry a stale label from the previous run.
    at.session_state.weighting = 'Automatic'
    at.run()
    assert not at.exception and not at.error and at.session_state.weighting == 'balanced'
    submit(at,'model_region','Caribbean')
    submit(at,'preset',translate(cb.CRIOLLO,'es'))
    submit(at,'profile_choice',translate(nomes.PROFILES['insular'],'en'))
    saved = deepcopy(at.session_state.sample_sizes)
    assert saved
    for prefix in ('balance_source_', 'balance_pop_', 'size_', 'cap_'):
        stale = next(w.key for w in at.selectbox if w.key and w.key.startswith(prefix))
        submit(at, stale, 'retired value')
        assert at.session_state.sample_sizes == saved
        assert not at.session_state.weight_caps
    submit(at,'model_region','Brazil')
    assert at.session_state.sources == sources
