"""Fixed cohort selection, preserved old recipes and actual observed counts."""
from copy import deepcopy
from _reference_revision_expectations import expected_reference_revision
from pathlib import Path
import hashlib,io,json,sys,unittest
import numpy as np
from ancestralidade import Panel,BRAZIL_CONTROLLED,BRAZIL_RESTRICTED,VERSION,LATAM_REFERENCE_NOTE
from modelos import validate_config,config_bytes
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from extend_restricted_subsets import select_ids,SEED
class RestrictedModelTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')
 def test_old_four_models_preserved_and_only_requested_cohorts_restricted(self):
  p=self.panel;old=json.loads((ROOT/'referencias/modelo_v1261_historico.json').read_text())['models']
  self.assertEqual(list(p.models)[:4],list(old))
  for name,sources in old.items():self.assertEqual(p.models[name],expected_reference_revision(sources))
  changed={'Península Itálica & Mediterrâneo':4,'Alemanha & Europa Central':4,'Povos Eslavos & Polacos':1,'Judeu Ashkenazi':1}
  baseline={s['label']:s for s in p.models[BRAZIL_CONTROLLED]}
  for src in p.models[BRAZIL_RESTRICTED]:
   if src['label'] in changed:self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in src['populations']),changed[src['label']])
   else:self.assertEqual(src,baseline[src['label']])
  self.assertFalse(any(s['label']=='França' for s in p.models[BRAZIL_RESTRICTED]))
 def test_counts_are_subsets_and_original_panel_is_byte_reconstructible(self):
  p=self.panel;columns=[]
  for cohort in p.manifest['restricted_subsets']['cohorts']:
   self.assertTrue(cohort['parent_counts_verified']);j=p.index[cohort['id']];k=p.index[cohort['subset_of']];columns.append(j)
   self.assertTrue(np.all(p.z['ac'][:,j]<=p.z['ac'][:,k]));self.assertTrue(np.all(p.z['called'][:,j]<=p.z['called'][:,k]))
   self.assertTrue(np.all(2*p.z['called'][:,j]-p.z['ac'][:,j]<=2*p.z['called'][:,k]-p.z['ac'][:,k]))
   self.assertTrue(np.all(p.z['called'][:,j]<=cohort['n']))
  data=dict(np.load(p.folder/'painel_contagens.npz',allow_pickle=False))
  for key in ['ac','called']:data[key]=np.ascontiguousarray(np.delete(data[key],columns,axis=1))
  data['populations']=np.delete(data['populations'],columns)
  output=io.BytesIO();np.savez_compressed(output,**data)
  self.assertEqual(hashlib.sha256(output.getvalue()).hexdigest(),p.manifest['restricted_subsets']['parent_panel_sha256'])
 def test_selection_has_no_genotype_input_and_configs_survive_round_trip(self):
  ids=['ref'+str(i) for i in range(10)]
  a=select_ids(ids,'Czech.HO',2);self.assertEqual(a,select_ids(ids[::-1],'Czech.HO',2))
  self.assertEqual(a,sorted(ids,key=lambda x:hashlib.sha256((SEED+':Czech.HO:'+x).encode()).hexdigest())[:2])
  p=self.panel;sources=deepcopy(p.models[BRAZIL_RESTRICTED]);config=validate_config(p,dict(version=VERSION,sources=sources))
  self.assertEqual(validate_config(p,json.loads(config_bytes(config)))['sources'],sources)
  for locale in ['en','es']:
   self.assertNotEqual(translate(BRAZIL_RESTRICTED,locale),BRAZIL_RESTRICTED)
   self.assertNotEqual(translate(LATAM_REFERENCE_NOTE,locale),LATAM_REFERENCE_NOTE)
  group=next(s for s in sources if s['label']=='Judeu Ashkenazi');group['populations'].append('Jew_Ashkenazi_Omit06.HO')
  with self.assertRaisesRegex(ValueError,'subamostra'):p.validate_sources(sources)
 def test_ui_fifth_option_and_saved_configuration(self):
  from streamlit.testing.v1 import AppTest
  p=self.panel;at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=30).run()
  at.selectbox(key='preset').select(BRAZIL_RESTRICTED).run();self.assertFalse(at.exception)
  self.assertEqual(at.session_state.sources,p.models[BRAZIL_RESTRICTED])
  for locale in ['en','es','pt']:
   at.selectbox(key='language').select(locale).run();self.assertFalse(at.exception)
   self.assertEqual(at.session_state.sources,p.models[BRAZIL_RESTRICTED])
 def test_v1270_saved_and_cached_defaults_migrate_but_custom_populations_survive(self):
  from modelos import migrate_preset_sources
  from streamlit.testing.v1 import AppTest
  p=self.panel;previous=json.loads((ROOT/'referencias/modelo_v1270_historico.json').read_text())['models']
  for name in list(p.models)[:4]:self.assertEqual(p.models[name],expected_reference_revision(previous[name]))
  old=deepcopy(previous[BRAZIL_RESTRICTED]);expected=p.models[BRAZIL_RESTRICTED]
  self.assertEqual(validate_config(p,dict(version='1.27.0',sources=old))['sources'],expected)
  self.assertEqual(migrate_preset_sources(p,old,BRAZIL_RESTRICTED,'1.27.0'),expected)
  self.assertEqual(old,previous[BRAZIL_RESTRICTED])
  self.assertEqual(next(s for s in old if s['label']=='Península Itálica & Mediterrâneo'),next(s for s in expected if s['label']=='Península Itálica & Mediterrâneo'))
  custom=deepcopy(old);next(s for s in custom if s['label']=='Península Itálica & Mediterrâneo')['populations']=['Italian_Lombardy.HO']
  self.assertEqual(validate_config(p,dict(version='1.27.0',sources=custom))['sources'],custom)
  at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=30)
  at.session_state.sources=old;at.session_state.preset=BRAZIL_RESTRICTED;at.session_state.model_version='1.27.0'
  at.run();self.assertFalse(at.exception);self.assertEqual(at.session_state.sources,expected)
  self.assertEqual(at.session_state.model_version,VERSION)
