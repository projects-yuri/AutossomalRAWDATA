"""Reference provenance, alias deduplication and intentional model omission."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest
import pandas as pd
from ancestralidade import Panel, analyze, simulated_raw, render_html
from modelos import validate_config, config_bytes, refresh_latam_sources
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from extend_european_references import unique_groups

class ExtensionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel=Panel(Path(__file__).resolve().parents[1]/'referencias')

    def test_alias_deduplication_excludes_previously_imported_people(self):
        fam=pd.DataFrame([['Old.DG','a.DG'],['New.HO','a.HO'],['New.HO','b.HO']])
        groups=unique_groups(fam,{'Old.DG'},[('Alias','New.HO','new')])
        self.assertEqual(groups[0][3],[2])
        self.assertEqual(groups[0][4]['excluded_duplicate_n'],1)

    def test_expanded_groups_and_provenance_totals(self):
        p=self.panel;groups={s['label']:s for s in p.models['América Latina']}
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Ibérico']['populations']),191)
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Judeu Sefardita/Mizharim']['populations']),54)
        ledger=p.manifest['iberian_jewish_extension']
        self.assertEqual(ledger['individuals_added'],25)
        self.assertEqual(sum(g['n'] for g in ledger['groups']),25)
        for g in ledger['groups']:
            self.assertEqual(g['original_family_n']-g['excluded_duplicate_n'],g['n'])
        self.assertIn('Iraqi_Jew.HO',groups['Judeu Sefardita/Mizharim']['populations'])

    def test_without_italian_model_survives_refresh_and_export_import(self):
        p=self.panel;s=p.models['América Latina — sem fonte italiana']
        self.assertFalse(any('Tuscany_TSI.DG' in x['populations'] for x in s))
        self.assertEqual(refresh_latam_sources(p,s),s)
        config=validate_config(p,dict(sources=s))
        self.assertEqual(validate_config(p,json.loads(config_bytes(config)))['sources'],s)

    def test_known_prior_groups_upgrade_without_reintroducing_italian(self):
        p=self.panel;s=deepcopy(p.models['América Latina — sem fonte italiana'])
        extras={'IberiaV66_Castilla_la_Mancha','IberiaV66_Catalonia','IberiaV66_Murcia','IberiaV66_Valencia',
                'Iraqi_Jew.HO','Jew_Libyan.HO','Jew_Moroccan.HO','Jew_Iraqi.DG'}
        for x in s:x['populations']=[v for v in x['populations'] if v not in extras]
        self.assertEqual(refresh_latam_sources(p,s),p.models['América Latina — sem fonte italiana'])

    def test_omission_is_disclosed_in_audit_and_localized_report(self):
        p=self.panel;raw=b'\n'.join(simulated_raw(p).splitlines()[:3003])+b'\n'
        r=analyze(p,raw,p.models['América Latina — sem fonte italiana'])
        self.assertTrue(any('não é uma estimativa de 0%' in w for w in r['warnings']))
        self.assertNotIn('Península Itálica & Mediterrâneo',{x['source'] for x in r['rows']})
        self.assertIn('not an estimate of 0%',render_html(r,'en'))

    def test_app_keeps_explicit_without_italian_selection(self):
        from streamlit.testing.v1 import AppTest
        at=AppTest.from_file(str(Path(__file__).resolve().parents[1]/'app.py'),default_timeout=30).run()
        at.selectbox(key='preset').select('América Latina — sem fonte italiana').run()
        next(b for b in at.button if b.label=='Carregar modelo').click().run()
        self.assertFalse(at.exception)
        self.assertFalse(any('Tuscany_TSI.DG' in s['populations'] for s in at.session_state['sources']))
        at.run()
        self.assertFalse(any('Tuscany_TSI.DG' in s['populations'] for s in at.session_state['sources']))
