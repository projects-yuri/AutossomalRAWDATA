import json,tempfile,unittest,zipfile
from copy import deepcopy
from pathlib import Path
import numpy as np
from streamlit.testing.v1 import AppTest
from ancestralidade import Panel, analyze, simulated_raw, export_result, african_sources, render_html, LATAM_REFERENCE_NOTE, LATAM_BROAD_POPULATIONS
from i18n import translate,LANGUAGES

ROOT=Path(__file__).resolve().parents[1]

class LocaleModelTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.panel=Panel(ROOT/'referencias')
  cls.raw=simulated_raw(cls.panel)

 def test_requested_model_compositions(self):
  p=self.panel
  self.assertEqual(set(p.models),{'América Latina','Norte da África','Oriente Médio — experimental'})
  for name,sources in p.models.items():
   p.validate_sources(sources)
   if name!='América Latina':self.assertEqual([s for s in sources if s['section']=='Subsaariano'],african_sources())
  latin=p.models['América Latina']
  self.assertEqual(next(s for s in latin if s['section']=='Indígena americano')['populations'],['Surui.HO','Pima.HO','Mixtec.HO'])
  mena=[s for s in latin if s['section']=='Ásia Ocidental e Norte da África']
  self.assertEqual(len(mena),2)
  self.assertFalse(any('Lebanese' in pop or 'Druze' in pop for s in mena for pop in s['populations']))
  jewish=next(s for s in mena if 'proxy judaico' in s['label'])
  self.assertEqual(set(jewish['populations']),{'Jew_Ashkenazi.HO','Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO'})

 def test_latam_regional_sources_use_actual_references(self):
  p=self.panel;sources=p.models['América Latina']
  self.assertEqual(len(sources),10)
  groups={s['label']:s for s in sources}
  self.assertIn('Ibérico',groups)
  self.assertNotIn('Ibérico — Peninsular',groups)
  self.assertNotIn('Ibérico — Atlântico',groups)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Ibérico']['populations']),174)
  self.assertIn('IBS_CanaryIslands.HO',groups['Ibérico']['populations'])
  self.assertFalse(any(x.startswith('Canary2018_') for src in sources for x in src['populations']))
  self.assertEqual(groups['Broadly European']['populations'],LATAM_BROAD_POPULATIONS)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Broadly European']['populations']),95)
  for language in ['en','es']:
   self.assertNotEqual(translate(LATAM_REFERENCE_NOTE,language),LATAM_REFERENCE_NOTE)
  self.assertEqual(groups['Costa da Mina']['populations'],['Yoruba.HO','Igbo.DG'])
  self.assertEqual(groups['Bantos Ocidentais']['populations'],['Kongo.DG','Semo2019_Umbundu'])
  self.assertEqual(p.catalog_by_id['Semo2019_Umbundu']['n'],20)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Bantos Orientais']['populations']),175)
  self.assertEqual(groups['Caçadores-coletores da África Austral']['populations'],['Khomani.HO','Ju_hoan_North.HO'])
  self.assertFalse(set(groups['Broadly European']['populations']) & set(groups['Ibérico']['populations']))
  self.assertNotIn('IBS_CanaryIslands.HO',groups['Broadly European']['populations'])
  self.assertEqual(p.catalog_by_id['Kongo.DG']['n'],1)
  self.assertEqual(p.catalog_by_id['IBS_CanaryIslands.HO']['n'],2)
  self.assertEqual(set(p.manifest['missing_requested_populations']),{'Açores','Ghana'})

 def test_each_model_runs_and_localized_export_preserves_values(self):
  for model in self.panel.models.values():
   r=analyze(self.panel,self.raw,model,name='Ana <DNA>')
   values=deepcopy(r['rows'])
   self.assertAlmostEqual(sum(s['percent'] for s in values),100,places=6)
   self.assertTrue(r['optimizer']['converged'])
   for lang in LANGUAGES:
    page=render_html(r,language=lang)
    self.assertIn('Ana &lt;DNA&gt;',page)
    self.assertIn('lang="'+('pt-BR' if lang=='pt' else lang)+'"',page)
    if lang!='pt':
     self.assertNotIn('Composição estimada',page)
     self.assertNotIn('Judeu sefardita',page)
    with tempfile.TemporaryDirectory() as tmp:
     archive=export_result(r,Path(tmp)/'result',language=lang)
     with zipfile.ZipFile(archive) as z:
      saved=json.loads(z.read('resultado.json'))
      self.assertEqual(saved['report_language'],lang)
      self.assertEqual(saved['rows'],values)
      self.assertTrue(z.read('ancestralidade.png').startswith(b'\x89PNG'))
   self.assertEqual(r['rows'],values)

 def test_language_switch_keeps_custom_population_selection(self):
  at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60).run()
  self.assertFalse(at.exception)
  original=deepcopy(at.session_state.sources)
  for lang in ['en','es','pt']:
   at.selectbox(key='language').select(lang).run()
   self.assertFalse(at.exception)
   self.assertEqual(at.session_state.sources,original)
   self.assertEqual(at.title[0].value,translate('Seu DNA, suas referências',lang))
   self.assertEqual(at.selectbox(key='preset').value,'América Latina')

if __name__=='__main__':unittest.main(verbosity=2)
