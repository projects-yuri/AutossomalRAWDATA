"""Sixth recipe remains independent, serializable and faithful to model 1."""
from copy import deepcopy
from _reference_revision_expectations import expected_reference_revision
from pathlib import Path
import hashlib,json,unittest
from ancestralidade import (Panel,VERSION,BRAZIL_NO_RECENT,BRAZIL_NATIVE_JEWISH_CONTROLLED,
 IMMIGRANT_SOURCE_LABELS,SEPHARDIC_MENA_EUROPE_LABEL,LATAM_REFERENCE_NOTE,JEWISH_PROXY_NOTE)
from modelos import validate_config,config_bytes,refresh_latam_sources
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]
class NativeJewishModelTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')
 def test_sixth_recipe_changes_only_two_sources_after_common_reference_policy(self):
  p=self.panel;old=json.loads((ROOT/'referencias/modelo_v1271_historico.json').read_text())
  self.assertEqual(list(p.models)[:5],list(old['models']))
  for name,sources in old['models'].items():self.assertEqual(p.models[name],expected_reference_revision(sources))
  self.assertEqual(hashlib.sha256((p.folder/'painel_contagens.npz').read_bytes()).hexdigest(),old['panel_sha256'])
  self.assertEqual(list(p.models)[5],BRAZIL_NATIVE_JEWISH_CONTROLLED)
  base={s['label']:s for s in p.models[BRAZIL_NO_RECENT]};src=p.models[BRAZIL_NATIVE_JEWISH_CONTROLLED]
  changed={'Judeu Ashkenazi':(['Jew_Ashkenazi_Restricted1.HO'],1),
   SEPHARDIC_MENA_EUROPE_LABEL:(['Turkish_Jew.HO'],8)}
  self.assertEqual([s['label'] for s in src],list(base))
  for s in src:
   if s['label'] in changed:
    pops,n=changed[s['label']];self.assertEqual(s['populations'],pops)
    self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in pops),n)
   else:self.assertEqual(s,base[s['label']])
  self.assertFalse(set(base)&IMMIGRANT_SOURCE_LABELS)
  seph=next(s for s in src if s['label']==SEPHARDIC_MENA_EUROPE_LABEL)
  self.assertNotIn('optional_populations',seph)
 def test_round_trip_custom_population_and_independent_model_lists(self):
  p=self.panel;original=deepcopy(p.models);src=p.models[BRAZIL_NATIVE_JEWISH_CONTROLLED]
  config=validate_config(p,dict(version=VERSION,sources=src))
  self.assertEqual(validate_config(p,json.loads(config_bytes(config)))['sources'],src)
  self.assertEqual(refresh_latam_sources(p,src),src)
  for label,pops in [('Indígenas Americanos',['Karitiana.HO']),(SEPHARDIC_MENA_EUROPE_LABEL,['Turkish_Jew.HO'])]:
   custom=deepcopy(src);s=next(s for s in custom if s['label']==label);s['populations']=pops;s.pop('optional_populations',None)
   self.assertEqual(validate_config(p,dict(version=VERSION,sources=custom))['sources'],custom)
  self.assertEqual(p.models,original)
  for lang in ['en','es']:
   for message in [BRAZIL_NATIVE_JEWISH_CONTROLLED,LATAM_REFERENCE_NOTE,JEWISH_PROXY_NOTE]:self.assertNotEqual(translate(message,lang),message)
 def test_ui_sixth_selection_language_switch_and_return_to_first(self):
  from streamlit.testing.v1 import AppTest
  p=self.panel;at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=30).run()
  self.assertEqual(len(at.selectbox(key='preset').options),6)
  at.selectbox(key='preset').select(BRAZIL_NATIVE_JEWISH_CONTROLLED).run()
  for lang in ['en','es','pt']:
   at.selectbox(key='language').select(lang).run();self.assertFalse(at.exception)
   self.assertEqual(at.session_state.sources,p.models[BRAZIL_NATIVE_JEWISH_CONTROLLED])
  at.selectbox(key='preset').select(BRAZIL_NO_RECENT).run();self.assertFalse(at.exception)
  self.assertEqual(at.session_state.sources,p.models[BRAZIL_NO_RECENT])
 def test_exact_v1280_sixth_migrates_without_overwriting_custom_edits(self):
  from modelos import migrate_preset_sources
  p=self.panel;previous=json.loads((ROOT/'referencias/modelo_v1280_historico.json').read_text())
  old=previous['models'][BRAZIL_NATIVE_JEWISH_CONTROLLED];saved=deepcopy(old)
  self.assertEqual(validate_config(p,dict(version='1.28.0',sources=old))['sources'],p.models[BRAZIL_NATIVE_JEWISH_CONTROLLED])
  self.assertEqual(migrate_preset_sources(p,old,BRAZIL_NATIVE_JEWISH_CONTROLLED,'1.28.0'),p.models[BRAZIL_NATIVE_JEWISH_CONTROLLED])
  custom=deepcopy(old);next(s for s in custom if s['label']=='Indígenas Americanos')['populations']=['Karitiana.HO']
  self.assertEqual(validate_config(p,dict(version='1.28.0',sources=custom))['sources'],custom)
  self.assertEqual(old,saved)
  for name,sources in list(previous['models'].items())[:5]:self.assertEqual(p.models[name],expected_reference_revision(sources))
