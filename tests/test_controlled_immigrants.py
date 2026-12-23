"""Reduced real cohorts: integrity, source preservation and UI persistence."""
from copy import deepcopy
from pathlib import Path
import json
import sys
import unittest
import numpy as np

from ancestralidade import (Panel, BRAZIL_NO_RECENT, BRAZIL_RECENT, BRAZIL_CONTROLLED,
    IMMIGRANT_SOURCE_LABELS, IBERIAN_PENINSULAR_LABEL, CONTROLLED_GERMAN_POPULATION,
    LATAM_REFERENCE_NOTE, JEWISH_PROXY_NOTE)
from modelos import refresh_latam_sources, validate_config, config_bytes
from i18n import translate

ROOT = Path(__file__).resolve().parents[1]


class ControlledImmigrantTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = Panel(ROOT / 'referencias')

    def test_full_iberian_and_all_nonimmigrant_sources_are_unchanged(self):
        p = self.panel
        baseline = p.models[BRAZIL_NO_RECENT]
        controlled = p.models[BRAZIL_CONTROLLED]
        self.assertEqual(len(controlled), 15)
        exempt=IMMIGRANT_SOURCE_LABELS|{'Judeu Sefardita — MENA & Europa','Norte da África'}
        self.assertEqual([s for s in controlled if s['label'] not in exempt], [s for s in baseline if s['label'] not in exempt])
        groups = {s['label']: s for s in controlled}
        for label, n in {IBERIAN_PENINSULAR_LABEL:189, 'Insular Ibérico':9, 'Alemanha & Europa Central':14,
                'Península Itálica & Mediterrâneo':7, 'Povos Eslavos & Polacos':4}.items():
            self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups[label]['populations']), n)
        self.assertEqual(set(groups['Península Itálica & Mediterrâneo']['populations']),
                         {'Italian_Lombardy.HO', 'Italian_Campania.HO'})
        self.assertEqual(groups['Alemanha & Europa Central']['optional_populations'],
                         [CONTROLLED_GERMAN_POPULATION])

    def test_real_german_subset_does_not_create_calls_or_alleles(self):
        p = self.panel
        child = p.index[CONTROLLED_GERMAN_POPULATION]
        parent = p.index['German_GSE73996']
        self.assertEqual(p.catalog_by_id[CONTROLLED_GERMAN_POPULATION]['n'], 4)
        self.assertEqual(p.catalog_by_id[CONTROLLED_GERMAN_POPULATION]['subset_of'], 'German_GSE73996')
        calls, ac = p.z['called'].astype(int), p.z['ac'].astype(int)
        self.assertTrue(np.all(calls[:, child] <= calls[:, parent]))
        self.assertTrue(np.all(ac[:, child] <= ac[:, parent]))
        self.assertTrue(np.all(2*calls[:, child]-ac[:, child] <= 2*calls[:, parent]-ac[:, parent]))
        self.assertTrue(np.any(calls[:, child] == 0))
        self.assertTrue(np.all(ac[calls[:, child] == 0, child] == 0))

    def test_parent_and_subset_cannot_be_double_counted_in_one_or_two_sources(self):
        p = self.panel
        for separate in (False, True):
            sources = deepcopy(p.models[BRAZIL_CONTROLLED])
            if separate:
                sources.append(dict(label='Parent cohort', section='Europeu', populations=['German_GSE73996']))
            else:
                next(s for s in sources if s['label']=='Alemanha & Europa Central')['populations'].append('German_GSE73996')
            with self.assertRaisesRegex(ValueError, 'subamostra'):
                p.validate_sources(sources)

    def test_saved_model_and_manual_edits_survive_refresh(self):
        p = self.panel
        for sources in (p.models[BRAZIL_CONTROLLED],
                [s for s in p.models[BRAZIL_CONTROLLED] if s['label']!='Povos Eslavos & Polacos']):
            before = deepcopy(sources)
            restored = validate_config(p, json.loads(config_bytes(dict(sources=sources))))
            self.assertEqual(restored['sources'], sources)
            self.assertEqual(refresh_latam_sources(p, sources), sources)
            self.assertEqual(sources, before)

    def test_unmeasured_optional_german_loci_keep_czech_coverage(self):
        p = self.panel
        groups = p.models[BRAZIL_CONTROLLED]
        freq, cov, _ = p.frequencies(groups)
        j = next(i for i,s in enumerate(groups) if s['label']=='Alemanha & Europa Central')
        c, g = p.index['Czech.HO'], p.index[CONTROLLED_GERMAN_POPULATION]
        missing = (p.z['called'][:,g] == 0) & (p.z['called'][:,c] > 0)
        self.assertGreater(int(missing.sum()), 1000)
        np.testing.assert_allclose(cov[:,j], p.z['called'][:,c]/10)
        np.testing.assert_allclose(freq[missing,j], (p.z['ac'][missing,c]+.5)/(2*p.z['called'][missing,c]+1))
        # Availability only: no assertion about the resulting ancestry weights.
        self.assertGreater(int(np.all(cov>=.8,axis=1).sum()), 10000)

    def test_fixed_selection_is_independent_of_input_order(self):
        sys.path.insert(0, str(ROOT / 'scripts'))
        try:
            from extend_controlled_immigrant_references import select_ids
            from extend_german_references import GERMAN_IDS
            chosen = select_ids(GERMAN_IDS)
            self.assertEqual(chosen, select_ids(list(reversed(GERMAN_IDS))))
            self.assertEqual(len(set(chosen)), 4)
            self.assertTrue(set(chosen) <= set(GERMAN_IDS))
        finally:
            sys.path.pop(0)

    def test_ui_switch_reload_and_localization_preserve_controlled_pools(self):
        from streamlit.testing.v1 import AppTest
        p = self.panel
        at = AppTest.from_file(str(ROOT / 'app.py'), default_timeout=30).run()
        self.assertEqual(at.selectbox(key='preset').value, BRAZIL_NO_RECENT)
        for name in (BRAZIL_CONTROLLED, BRAZIL_RECENT, BRAZIL_CONTROLLED, BRAZIL_NO_RECENT):
            at.selectbox(key='preset').select(name).run()
            self.assertFalse(at.exception)
            self.assertEqual(at.session_state.sources, p.models[name])
        at.selectbox(key='preset').select(BRAZIL_CONTROLLED).run()
        at.session_state.model_version='1.20.0'
        at.run()
        self.assertFalse(at.exception)
        self.assertEqual(at.session_state.sources, p.models[BRAZIL_CONTROLLED])
        for language in ('en','es'):
            at.selectbox(key='language').select(language).run()
            self.assertFalse(at.exception)
            self.assertEqual(at.session_state.sources, p.models[BRAZIL_CONTROLLED])
            for label in (BRAZIL_CONTROLLED, LATAM_REFERENCE_NOTE, JEWISH_PROXY_NOTE):
                self.assertNotEqual(translate(label, language), label)
