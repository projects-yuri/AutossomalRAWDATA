"""Profile exclusions survive reload/import; Trace uses the unrounded 0.50 boundary."""
from copy import deepcopy
from pathlib import Path
import json,unittest
from ancestralidade import (Panel,BRAZIL_NO_RECENT,BRAZIL_RECENT,BRAZIL_CONTROLLED,BRAZIL_OUTLIERS,BRAZIL_RESTRICTED,BRAZIL_NATIVE_JEWISH_CONTROLLED,IMMIGRANT_SOURCE_LABELS,
    SEPHARDIC_INTERMEDIATE_POPULATIONS,SEPHARDIC_MENA_EUROPE_LABEL,SEPHARDIC_MENA_EUROPE_POPULATIONS,report_sections,percent,SEPHARDIC_RECENT_POPULATIONS,regional_iberian_sources,IBERIAN_PENINSULAR_LABEL)
from modelos import validate_config,config_bytes,refresh_latam_sources

ROOT=Path(__file__).resolve().parents[1]

class BrazilProfileTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_both_profiles_round_trip_without_reintroducing_excluded_sources(self):
        p=self.panel;self.assertEqual(list(p.models)[:6],[BRAZIL_NO_RECENT,BRAZIL_RECENT,BRAZIL_CONTROLLED,BRAZIL_OUTLIERS,BRAZIL_RESTRICTED,BRAZIL_NATIVE_JEWISH_CONTROLLED])
        for name,expected in list(p.models.items())[:6]:
            original=deepcopy(expected);config=validate_config(p,dict(sources=expected))
            restored=validate_config(p,json.loads(config_bytes(config)))
            self.assertEqual(restored['sources'],expected)
            self.assertEqual(refresh_latam_sources(p,expected),expected)
            self.assertEqual(expected,original)
            labels={s['label'] for s in restored['sources']}
            self.assertEqual(bool(labels & IMMIGRANT_SOURCE_LABELS),name not in (BRAZIL_NO_RECENT,BRAZIL_NATIVE_JEWISH_CONTROLLED))
        groups=[{s['label']:s for s in p.models[name]} for name in list(p.models)[:6]]
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups[0][IBERIAN_PENINSULAR_LABEL]['populations']),220)
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups[1][IBERIAN_PENINSULAR_LABEL]['populations']),20)
        for g,pops,n in zip(groups,[SEPHARDIC_INTERMEDIATE_POPULATIONS,SEPHARDIC_RECENT_POPULATIONS,SEPHARDIC_RECENT_POPULATIONS],[20,14,14]):
            self.assertEqual(g[SEPHARDIC_MENA_EUROPE_LABEL]['populations'],pops)
            self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in g[SEPHARDIC_MENA_EUROPE_LABEL]['populations']),n)
            self.assertFalse(any(x in {'Druze.HO','Iraqi_Jew.HO','Iranian_Jew.HO','Georgian_Jew.HO'} for x in g[SEPHARDIC_MENA_EUROPE_LABEL]['populations']))

    def test_trace_uses_strict_half_percent_boundary(self):
        r=dict(rows=[dict(source=n,section='Europeu',percent=v) for n,v in [('main',99.0001),('edge',.5),('trace',.4999)]])
        original=deepcopy(r);sections=report_sections(r)
        self.assertEqual([x['source'] for x in sections[0][2]],['main','edge'])
        self.assertEqual([x['source'] for x in sections[-1][2]],['trace'])
        self.assertEqual(percent(.5),'0,50%');self.assertEqual(percent(.4999),'<0,50%')
        self.assertAlmostEqual(sum(s[3] for s in sections),100)
        self.assertEqual(r,original)

    def test_switching_presets_applies_distinct_iberian_counts_immediately(self):
        from streamlit.testing.v1 import AppTest
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=30).run()
        self.assertEqual(at.selectbox(key='preset').value,BRAZIL_NO_RECENT)
        at.selectbox(key='preset').select(BRAZIL_RECENT).run()
        self.assertFalse(at.exception)
        self.assertEqual(at.session_state.sources,self.panel.models[BRAZIL_RECENT])
        at.selectbox(key='preset').select(BRAZIL_NO_RECENT).run()
        self.assertFalse(at.exception)
        self.assertEqual(at.session_state.sources,self.panel.models[BRAZIL_NO_RECENT])
