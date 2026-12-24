import csv,io,json,tempfile,unittest,zipfile
from copy import deepcopy
from pathlib import Path
import numpy as np
from streamlit.testing.v1 import AppTest
from ancestralidade import Panel, analyze, simulated_raw, export_result, african_sources, render_html, LATAM_REFERENCE_NOTE, LATAM_BROAD_POPULATIONS, percent, report_rows, report_sections
from i18n import translate,LANGUAGES

ROOT=Path(__file__).resolve().parents[1]

class LocaleModelTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  cls.panel=Panel(ROOT/'referencias')
  cls.raw=simulated_raw(cls.panel)

 def test_requested_model_compositions(self):
  p=self.panel
  self.assertEqual(set(p.models),{'Brasil - Amostra com Imigrantes Recentes','Brasil - Sem Amostras de Imigrantes Recentes','Brasil - Imigrantes Controlados','Amostras imigrantes controladas (Outlier Brasileiros)','Brasil - Imigrantes Supercontrolados (experimental)','Brasil - Sem Imigrantes & Indigena/Judeu Controlado','Cone Sul — Modelo Colonial Padrão','Cone Sul — Modelo Moderno (Imigrantes Controlados)','Turquia e Cáucaso — Referências modernas','Caríbe — Modelo Colonial Padrão','Caríbe — Modelo Moderno (Imigrantes Controlados)','Dominicano','Dominicano - Descendente de Ibéricos Recentes (Criollo)'})
  for sources in p.models.values():p.validate_sources(sources)
  latin=p.models['Brasil - Amostra com Imigrantes Recentes']
  self.assertEqual(next(s for s in latin if s['section']=='Indígena americano')['populations'],['Surui.HO','Karitiana.HO'])
  mena=[s for s in latin if s['section']=='Ásia Ocidental e Norte da África']
  self.assertEqual(len(mena),2)
  self.assertFalse(any('Lebanese' in pop for s in mena for pop in s['populations']))
  jewish=next(s for s in latin if s['label']=='Judeu Sefardita — MENA & Europa')
  self.assertEqual(jewish['populations'],['Turkish_Jew.HO','Sephardic_Bulgaria_GSE21478'])

 def test_latam_regional_sources_use_actual_references(self):
  p=self.panel;sources=p.models['Brasil - Amostra com Imigrantes Recentes']
  self.assertEqual(len(sources),15)
  groups={s['label']:s for s in sources}
  self.assertIn('Península Ibérica',groups)
  self.assertNotIn('Ibérico — Peninsular',groups)
  self.assertNotIn('Ibérico — Atlântico',groups)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Península Ibérica']['populations']),28)
  self.assertNotIn('IBS_CanaryIslands.HO',groups['Península Ibérica']['populations'])
  self.assertFalse(any(x.startswith('Canary2018_') for src in sources for x in src['populations']))
  self.assertEqual(groups['Alemanha & Europa Central']['populations'],LATAM_BROAD_POPULATIONS)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Alemanha & Europa Central']['populations']),32)
  self.assertEqual(groups['Alemanha & Europa Central']['populations'],['German_GSE73996','Czech.HO'])
  self.assertFalse(any(x.startswith('English') for src in sources for x in src['populations']))
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Península Itálica & Mediterrâneo']['populations']),7)
  self.assertEqual(set(groups['Península Itálica & Mediterrâneo']['populations']),{'Italian_Lombardy.HO','Italian_Campania.HO'})
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Judeu Sefardita — MENA & Europa']['populations']),14)
  for language in ['en','es']:
   self.assertNotEqual(translate(LATAM_REFERENCE_NOTE,language),LATAM_REFERENCE_NOTE)
  # Ampersands must not split the translated category into untranslated pieces.
  rendered_sources=[groups['Alemanha & Europa Central'],groups['Península Itálica & Mediterrâneo']]
  result=dict(name='Example',rows=[dict(source=s['label'],section='Europeu',percent=50,
      reference_n=sum(p.catalog_by_id[x]['n'] for x in s['populations']),populations=s['populations'])
      for s in rendered_sources],warnings=[],reference_manifest=[dict(**s,
      n=sum(p.catalog_by_id[x]['n'] for x in s['populations']),
      population_details=[p.catalog_by_id[x] for x in s['populations']]) for s in rendered_sources],
      qc=dict(n_snps=1000,n_chromosomes=22))
  page=render_html(result,'en')
  self.assertIn('Germany &amp; Central Europe',page)
  self.assertIn('Italian Peninsula &amp; Mediterranean',page)
  self.assertNotIn('Península Itálica',page)
  self.assertEqual(groups['Golfo da Guiné']['populations'],['Yoruba.HO','ESN.HO','Igbo.DG','Mende.HO','Mende.DG'])
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Golfo da Guiné']['populations']),34)
  self.assertEqual(groups['Judeu Ashkenazi']['populations'],['Jew_Ashkenazi.HO'])
  self.assertEqual(groups['Judeu Ashkenazi']['section'],'Europeu')
  self.assertEqual(groups['Bantos Ocidentais']['populations'],['Kongo.DG','Semo2019_Umbundu','Semo2019_Nyaneka','Semo2019_Ganguela'])
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Bantos Ocidentais']['populations']),40)
  self.assertEqual(p.catalog_by_id['Semo2019_Umbundu']['n'],20)
  self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Bantos Orientais']['populations']),14)
  self.assertEqual(groups['Bantos Orientais']['populations'],['BantuKenya.HO','LWK.HO','Luhya.HO'])
  self.assertFalse(any(x.startswith('Semo2019_') for x in groups['Bantos Orientais']['populations']))
  self.assertEqual(groups['Caçadores-coletores da África Austral']['populations'],['Ju_hoan_North.HO'])
  self.assertFalse(set(groups['Alemanha & Europa Central']['populations']) & set(groups['Península Ibérica']['populations']))
  self.assertNotIn('IBS_CanaryIslands.HO',groups['Alemanha & Europa Central']['populations'])
  self.assertEqual(p.catalog_by_id['Kongo.DG']['n'],1)
  self.assertEqual(p.catalog_by_id['IBS_CanaryIslands.HO']['n'],2)
  self.assertEqual(set(p.manifest['missing_requested_populations']),{'Açores','Ghana','Irish','Togo','Benim'})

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
     self.assertNotIn('Judeu Sefardita',page)
     self.assertNotIn('Judeu Ashkenazi',page)
    with tempfile.TemporaryDirectory() as tmp:
     archive=export_result(r,Path(tmp)/'result',language=lang)
     with zipfile.ZipFile(archive) as z:
      saved=json.loads(z.read('resultado.json'))
      self.assertEqual(saved['report_language'],lang)
      self.assertEqual(saved['rows'],values)
      self.assertTrue(z.read('ancestralidade.png').startswith(b'\x89PNG'))
   self.assertEqual(r['rows'],values)

 def test_small_percentages_are_hidden_and_sorted_without_changing_audit_values(self):
  for lang in LANGUAGES:
   self.assertEqual(percent(0,lang),'')
   self.assertEqual(percent(.009999,lang),'')
   self.assertEqual(percent(.01,lang),'0.01%' if lang=='en' else '0,01%')
  sources=[dict(label='Minimum',section='Europeu',populations=['English_Kent.HO']),
           dict(label='Second',section='Europeu',populations=['Spanish_Andalucia.HO']),
           dict(label='Main',section='Europeu',populations=['Spanish_Galicia.HO'])]
  result=dict(name='Display test',rows=[dict(source=s['label'],section=s['section'],
              percent=v,reference_n=5,populations=s['populations']) for s,v in zip(sources,[.005,20,79.995])],
      warnings=[],interpretation='Exploratory',qc=dict(n_snps=1000,n_chromosomes=22),
      panel=dict(n_snps=28228),reference_manifest=[dict(**s,n=5,
      population_details=[self.panel.catalog_by_id[s['populations'][0]]]) for s in sources],
      config=dict(sources=sources),chromosomes=[])
  original=deepcopy(result)
  page=render_html(result)
  self.assertNotIn('<strong>Minimum</strong>',page)
  self.assertNotIn('<footer',page)
  self.assertNotIn('Pesos exploratórios condicionais',page)
  self.assertLess(page.index('<strong>Main</strong>'),page.index('<strong>Second</strong>'))
  with tempfile.TemporaryDirectory() as tmp:
   archive=export_result(result,Path(tmp)/'blank',language='en')
   with zipfile.ZipFile(archive) as z:
    saved=json.loads(z.read('resultado.json'))
    self.assertEqual(saved['rows'],original['rows'])
    records=list(csv.DictReader(io.StringIO(z.read('percentuais.csv').decode())))
    self.assertEqual([r['source'] for r in records],['Main','Second'])
    self.assertEqual(float(records[0]['percent']),79.995)
    self.assertEqual(float(records[1]['percent']),20)
  self.assertEqual(result,original)

 def test_visible_order_threshold_boundary_and_empty_sections(self):
  result={'rows':[dict(source=n,section=s,percent=v) for n,s,v in [
      ('Broad','Europeu',6.26),('Iberian','Europeu',34.06),('Mediterranean','Europeu',9.02),
      ('Tiny','Europeu',.005),('Boundary','Subsaariano',.01),
      ('Tie first','Subsaariano',4),('Tie second','Subsaariano',4),
      ('Hidden section','Oceania',.001)]]}
  original=deepcopy(result)
  self.assertEqual([r['source'] for r in report_rows(result)],
      ['Iberian','Mediterranean','Broad','Tie first','Tie second','Boundary'])
  sections=report_sections(result)
  self.assertEqual([s[0] for s in sections],['Europeu','Subsaariano','Trace'])
  self.assertAlmostEqual(sections[0][3],34.06+9.02+6.26)
  self.assertEqual(result,original)

 def test_language_switch_keeps_custom_population_selection(self):
  at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60).run()
  self.assertFalse(at.exception)
  original=deepcopy(at.session_state.sources)
  for lang in ['en','es','pt']:
   at.selectbox(key='language').select(lang).run()
   self.assertFalse(at.exception)
   self.assertEqual(at.session_state.sources,original)
   self.assertTrue(any('ya-masthead' in md.value and '<h1>'+translate('Análise de ancestralidade',lang)+'</h1>' in md.value for md in at.markdown))
   self.assertEqual(at.selectbox(key='preset').value,'Brasil - Sem Amostras de Imigrantes Recentes')

if __name__=='__main__':unittest.main(verbosity=2)
