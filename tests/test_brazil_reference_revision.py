"""Brazil-only modern references, one African cohort each, intact panel and models."""
from copy import deepcopy
from pathlib import Path
import hashlib,json,unittest
import numpy as np
from ancestralidade import Panel, VERSION, reference_description, demonstration_sources
from modelos import validate_config,migrate_preset_sources,config_bytes
from _reference_revision_expectations import expected_reference_revision
ROOT=Path(__file__).resolve().parents[1]

class BrazilReferenceRevisionTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.panel=Panel(ROOT/'referencias')
  cls.prior=json.loads((ROOT/'referencias/modelo_v1301_historico.json').read_text())

 def test_only_requested_groups_changed(self):
  p=self.panel
  self.assertEqual(list(p.models)[:6],list(self.prior['models']))
  self.assertEqual(hashlib.sha256((p.folder/'painel_contagens.npz').read_bytes()).hexdigest(),self.prior['panel_sha256'])
  for name,sources in list(p.models.items())[:6]:
   self.assertEqual(sources,expected_reference_revision(self.prior['models'][name]))
   p.validate_sources(sources)
   frequencies,coverage,manifest=p.frequencies(sources)
   self.assertTrue(np.isfinite(frequencies).all())
   self.assertEqual(frequencies.shape,coverage.shape)
   details={source['label']:source for source in manifest}
   for label,ids,n in [
    ('Indígenas Americanos',['Surui.HO','Karitiana.HO'],20),
    ('Caçadores-coletores da África Central',['Mbuti.HO'],10),
    ('Caçadores-coletores da África Austral',['Ju_hoan_North.HO'],5),
   ]:
    self.assertEqual(details[label]['populations'],ids)
    self.assertEqual(details[label]['n'],n)
   row={'source':'Indígenas Americanos'}
   for lang,label in [('pt','Indígenas Brasileiros'),('en','Brazilian Indigenous Peoples'),('es','Pueblos indígenas brasileños')]:
    description=reference_description(row,{'reference_manifest':manifest},lang)
    self.assertIn(label,description)
    self.assertNotIn('Suruí',description)
  self.assertTrue(set(['Pima.HO','Mixtec.HO','Biaka.HO','Khomani.HO']) <= set(p.catalog_by_id))
  demo=demonstration_sources(p.catalog)
  self.assertEqual(demo[-1]['populations'],['Surui.HO','Karitiana.HO'])

 def test_exact_defaults_migrate_and_custom_choices_do_not(self):
  p=self.panel
  for name,previous in self.prior['models'].items():
   original=deepcopy(previous)
   self.assertEqual(migrate_preset_sources(p,previous,name,'1.30.1'),p.models[name])
   self.assertEqual(validate_config(p,dict(version='1.30.1',sources=previous))['sources'],p.models[name])
   self.assertEqual(previous,original)
   # Current-version custom imports may intentionally retain the previous panel.
   self.assertEqual(validate_config(p,dict(version=VERSION,sources=previous))['sources'],previous)
   custom=deepcopy(previous)
   next(s for s in custom if s['label']=='Indígenas Americanos')['populations']=['Karitiana.HO']
   self.assertEqual(validate_config(p,dict(version='1.30.1',sources=custom))['sources'],custom)
   canonical=validate_config(p,dict(version=VERSION,sources=p.models[name]))
   self.assertEqual(validate_config(p,json.loads(config_bytes(canonical)))['sources'],p.models[name])

if __name__=='__main__':unittest.main()
