import csv,io,json,tempfile,unittest,zipfile
from copy import deepcopy
from pathlib import Path
import numpy as np
from streamlit.testing.v1 import AppTest
from ancestralidade import Panel, analyze, simulated_raw, export_result, african_sources, render_html, LATAM_REFERENCE_NOTE, LATAM_BROAD_POPULATIONS, percent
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
  self.assertEqual(set(jewish['populations']),{'Jew_Ashkenazi.HO','Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO','Moroccan_Jew.HO','Tunisian_Jew.HO'})

 def test_latam_regional_sources_use_actual_references(self):
  p=self.panel;sources=p.models['América Latina']
  self.assertEqual(len(sources),11)
  groups={s['label']:s for s in sources}
  self.assertIn('Ibérico',groups)
  self.assertNotIn('Ibérico — Peninsular',groups)
  self.assertNotIn('Ibérico — Atlântico',groups)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Ibérico']['populations']),174)
  self.assertIn('IBS_CanaryIslands.HO',groups['Ibérico']['populations'])
  self.assertFalse(any(x.startswith('Canary2018_') for src in sources for x in src['populations']))
  self.assertEqual(groups['Broadly European']['populations'],LATAM_BROAD_POPULATIONS)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Broadly European']['populations']),66)
  self.assertTrue(all(x.startswith('English') for x in groups['Broadly European']['populations']))
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Mediterrâneo']['populations']),73)
  self.assertEqual(set(groups['Mediterrâneo']['populations']),{'Greek.HO','Greek_Central_Macedonia.HO','Greek_WGA.HO','Italian_North.HO','Italian_Calabria.HO','Sicilian.HO'})
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Judeu sefardita — proxy judaico amplo']['populations']),48)
  for language in ['en','es']:
   self.assertNotEqual(translate(LATAM_REFERENCE_NOTE,language),LATAM_REFERENCE_NOTE)
  self.assertEqual(groups['Costa da Mina']['populations'],['Yoruba.HO','Igbo.DG'])
  self.assertEqual(groups['Bantos Ocidentais']['populations'],['Kongo.DG','Semo2019_Umbundu','Semo2019_Nyaneka','Semo2019_Ganguela'])
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Bantos Ocidentais']['populations']),40)
  self.assertEqual(p.catalog_by_id['Semo2019_Umbundu']['n'],20)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Bantos Orientais']['populations']),175)
  self.assertEqual(groups['Caçadores-coletores da África Austral']['populations'],['Khomani.HO','Ju_hoan_North.HO'])
  self.assertFalse(set(groups['Broadly European']['populations']) & set(groups['Ibérico']['populations']))
  self.assertNotIn('IBS_CanaryIslands.HO',groups['Broadly European']['populations'])
  self.assertEqual(p.catalog_by_id['Kongo.DG']['n'],1)
  self.assertEqual(p.catalog_by_id['IBS_CanaryIslands.HO']['n'],2)
  self.assertEqual(set(p.manifest['missing_requested_populations']),{'Açores','Ghana','Irish','German'})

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

 def test_small_percentages_are_blank_without_changing_audit_values(self):
  for lang in LANGUAGES:
   self.assertEqual(percent(0,lang),'')
   self.assertEqual(percent(.009999,lang),'')
   self.assertEqual(percent(.01,lang),'0.01%' if lang=='en' else '0,01%')
  sources=[dict(label='Minimum',section='Europeu',populations=['English_Kent.HO']),
           dict(label='Main',section='Europeu',populations=['Spanish_Galicia.HO'])]
  result=dict(name='Display test',rows=[dict(source=s['label'],section=s['section'],
              percent=v,reference_n=5,populations=s['populations']) for s,v in zip(sources,[.005,99.995])],
      warnings=[],interpretation='Exploratory',qc=dict(n_snps=1000,n_chromosomes=22),
      panel=dict(n_snps=28228),reference_manifest=[dict(**s,n=5,
      population_details=[self.panel.catalog_by_id[s['populations'][0]]]) for s in sources],
      config=dict(sources=sources),chromosomes=[])
  original=deepcopy(result)
  page=render_html(result)
  self.assertIn('<strong>Minimum</strong>',page)
  self.assertIn('</small></div><b></b>',page)
  with tempfile.TemporaryDirectory() as tmp:
   archive=export_result(result,Path(tmp)/'blank',language='en')
   with zipfile.ZipFile(archive) as z:
    saved=json.loads(z.read('resultado.json'))
    self.assertEqual(saved['rows'],original['rows'])
    records=list(csv.DictReader(io.StringIO(z.read('percentuais.csv').decode())))
    self.assertEqual(records[0]['percent'],'')
    self.assertEqual(float(records[1]['percent']),99.995)
  self.assertEqual(result,original)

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
