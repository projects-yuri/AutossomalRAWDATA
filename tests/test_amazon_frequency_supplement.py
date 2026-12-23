from _reference_revision_expectations import expected_iberian_split
from copy import deepcopy
from pathlib import Path
import hashlib,json,unittest
import numpy as np
from ancestralidade import Panel,VERSION,source
from amazon_frequencies import DEFAULT_AMAZON_FREQUENCIES
from modelos import validate_config,config_bytes
ROOT=Path(__file__).resolve().parents[1]
class AmazonFrequencySupplementTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.panel=Panel(ROOT/'referencias')
 def test_all_six_models_only_change_native_and_preserve_count_panel(self):
  p=self.panel; prior=json.loads((p.folder/'modelo_v1310_historico.json').read_text())
  self.assertEqual(hashlib.sha256((p.folder/'painel_contagens.npz').read_bytes()).hexdigest(),prior['panel_sha256'])
  self.assertEqual(len(p.published_catalog),8)
  self.assertEqual(sum(c['n'] for c in p.published_catalog.values()),58)
  self.assertEqual(sum(p.published_catalog[k]['n'] for k in DEFAULT_AMAZON_FREQUENCIES),35)
  self.assertEqual({k for k,c in p.published_catalog.items() if c['default_enabled']},set(DEFAULT_AMAZON_FREQUENCIES))
  for name,new in list(p.models.items())[:6]:
   old=prior['models'][name];expected=deepcopy(old)
   src=next(s for s in expected if s['label']=='Indígenas Americanos')
   src['frequency_supplements']=DEFAULT_AMAZON_FREQUENCIES
   north=next(s for s in expected if s['label']=='Norte da África')
   north.update(populations=['Moroccan.HO','Mozabite_Controlled3.HO','Algerian_Controlled3.HO'],optional_populations=['Mozabite_Controlled3.HO','Algerian_Controlled3.HO'])
   next(s for s in expected if s['label']=='Golfo da Guiné')['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
   self.assertEqual(expected_iberian_split(expected),new)
   self.assertEqual(validate_config(p,dict(version='1.31.0',sources=old))['sources'],new)
   self.assertEqual(validate_config(p,dict(version=VERSION,sources=old))['sources'],old)
   c=validate_config(p,dict(version=VERSION,sources=new))
   self.assertEqual(validate_config(p,json.loads(config_bytes(c)))['sources'],new)
   native_baseline=deepcopy(old)
   next(s for s in native_baseline if s['label']=='Norte da África').update(north)
   next(s for s in native_baseline if s['label']=='Golfo da Guiné')['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
   oldP,oldcov,_=p.frequencies(expected_iberian_split(native_baseline))
   newP,newcov,m=p.frequencies(new)
   np.testing.assert_array_equal(oldcov,newcov)
   j=next(i for i,x in enumerate(new) if x['label']=='Indígenas Americanos')
   mask=np.any([np.isfinite(p.published_frequencies[x]) for x in DEFAULT_AMAZON_FREQUENCIES],axis=0)
   self.assertEqual(int(mask.sum()),1093)
   np.testing.assert_array_equal(oldP[~mask,j],newP[~mask,j])
   np.testing.assert_array_equal(np.delete(oldP,j,axis=1),np.delete(newP,j,axis=1))
   self.assertTrue(np.any(oldP[mask,j]!=newP[mask,j]))
   self.assertEqual(m[j]['n'],20)
   self.assertEqual(m[j]['published_frequency_participants'],35)
   metrics=p.reference_metrics(new,np.arange(len(mask)))
   self.assertEqual(metrics[j]['published_frequency_matched_fitted_snps'],1093)
   self.assertEqual(metrics[j]['selected_individuals'],20)
 def test_duplicate_and_non_native_supplements_rejected(self):
  p=self.panel;s=deepcopy(next(iter(p.models.values())))
  s[0]['frequency_supplements']=DEFAULT_AMAZON_FREQUENCIES
  with self.assertRaises(ValueError):p.validate_sources(s)
  del s[0]['frequency_supplements']
  a=next(x for x in s if x.get('frequency_supplements'))
  a['frequency_supplements']=[DEFAULT_AMAZON_FREQUENCIES[0]]*2
  with self.assertRaises(ValueError):p.validate_sources(s)
 def test_UI_model_switch_and_frequency_selector(self):
  from streamlit.testing.v1 import AppTest
  p=self.panel;at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
  self.assertFalse(at.exception)
  for name in list(p.models)[:6]:
   at.selectbox(key='preset').select(name).run();self.assertFalse(at.exception)
   self.assertEqual(at.session_state.sources,p.models[name])
   extra=next(x for x in at.multiselect if '_amazon' in (x.key or ''))
   self.assertEqual(len(extra.value),6);self.assertEqual(len(extra.options),8)
  extra.set_value([]).run();self.assertFalse(at.exception)
  spec=next(x for x in at.session_state.sources if x['label']=='Indígenas Americanos')
  self.assertNotIn('frequency_supplements',spec)

if __name__=='__main__':unittest.main()
