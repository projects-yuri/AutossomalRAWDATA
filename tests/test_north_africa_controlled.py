from _reference_revision_expectations import expected_iberian_split
from copy import deepcopy
from pathlib import Path
import json,unittest
import numpy as np
from ancestralidade import Panel,VERSION,render_html
from modelos import validate_config
from i18n import translate
from north_africa import CONTROLLED_NORTH_AFRICAN,NORTH_AFRICAN_POPULATIONS
ROOT=Path(__file__).resolve().parents[1]
class NorthAfricaTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.p=Panel(ROOT/'referencias')
  cls.old=json.loads((cls.p.folder/'modelo_v1332_historico.json').read_text())['models']
 def test_counts_and_coverage(self):
  p=self.p
  with np.load(p.folder/'painel_contagens.npz',allow_pickle=False) as old:
   for k in ('ac','called'):
    np.testing.assert_array_equal(p.z[k][:,:old[k].shape[1]],old[k])
  for name,src in list(p.models.items())[:6]:
   previous=self.old[name];j=next(i for i,s in enumerate(src) if s['label']=='Norte da África')
   expected=expected_iberian_split(previous)
   expected[j].update(populations=NORTH_AFRICAN_POPULATIONS,optional_populations=CONTROLLED_NORTH_AFRICAN)
   next(s for s in expected if s['label']=='Golfo da Guiné')['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
   self.assertEqual(src,expected)
   baseline=expected_iberian_split(previous)
   next(s for s in baseline if s['label']=='Golfo da Guiné')['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
   before,cov1,_=p.frequencies(baseline);after,cov2,_=p.frequencies(src)
   np.testing.assert_array_equal(cov1,cov2)
   np.testing.assert_array_equal(np.delete(before,j,axis=1),np.delete(after,j,axis=1))
   self.assertTrue(np.any(before[:,j]!=after[:,j]))
   self.assertEqual(validate_config(p,dict(version='1.33.2',sources=previous))['sources'],src)
   custom=deepcopy(previous);custom[0]['label']='Minha referência'
   self.assertEqual(validate_config(p,dict(version='1.33.2',sources=custom))['sources'],custom)
   self.assertEqual(validate_config(p,dict(version=VERSION,sources=previous))['sources'],previous)
  for k in CONTROLLED_NORTH_AFRICAN:
   self.assertEqual(p.catalog_by_id[k]['n'],3)
   i=p.index[k];self.assertTrue(np.all(p.z['called'][:,i]<=3));self.assertTrue(np.all(p.z['ac'][:,i]<=2*p.z['called'][:,i]))
  sources=deepcopy(next(iter(p.models.values())))
  north=next(s for s in sources if s['label']=='Norte da África');north['populations'].append('Mozabite.HO')
  with self.assertRaisesRegex(ValueError,'subamostra'):p.validate_sources(sources)
 def test_display_names(self):
  result=dict(name='Exemplo',warnings=[],rows=[
   dict(source='Judeu Sefardita — MENA & Europa',section='Ásia Ocidental e Norte da África',percent=10),
   dict(source='Península Ibérica',section='Europeu',percent=90)])
  self.assertEqual(translate('Europeu','pt'),'Europa')
  for lang,label in [('pt','Judeus Sefarditas'),('en','Sephardic Jewish'),('es','Judíos sefardíes')]:
   page=render_html(result,lang,show_references=False)
   self.assertIn('>'+label+'</strong>',page)
   self.assertNotIn('Sephardic Jewish — MENA &amp; Europe',page)
   self.assertNotIn('Judeu Sefardita — MENA &amp; Europa',page)
if __name__=='__main__':unittest.main()
