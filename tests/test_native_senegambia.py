"""Real cohorts, one Indigenous source, no constrained ancestry coefficients."""
from copy import deepcopy
from pathlib import Path
import json,unittest
from ancestralidade import Panel,SENEGAMBIA_LABEL,SENEGAMBIA_POPULATIONS,NATIVE_AMERICAN_POPULATIONS,MANDENKA_SUBSET
from modelos import refresh_latam_sources,validate_config
from diagnosticos import ashkenazi_redistribution
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]

class NativeSenegambiaTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

 def test_every_model_has_one_expanded_native_and_disjoint_mandenka_source(self):
  p=self.panel
  for name,sources in p.models.items():
   p.validate_sources(sources)
   indigenous=[s for s in sources if s['section']=='Indígena americano']
   self.assertEqual(len(indigenous),1)
   self.assertEqual(indigenous[0]['populations'],['Surui.HO','Karitiana.HO'] if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else NATIVE_AMERICAN_POPULATIONS)
   self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in indigenous[0]['populations']),20 if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else 44)
   self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in ['Karitiana.HO','Surui.HO']),20)
   west=next(s for s in sources if s['label']==SENEGAMBIA_LABEL)
   self.assertEqual(west['populations'],[MANDENKA_SUBSET])
   self.assertEqual(west['section'],'Subsaariano')
   self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in west['populations']),8)
   self.assertEqual(sum(MANDENKA_SUBSET in s['populations'] for s in sources),1)
   self.assertFalse(any('ful' in x.lower() for s in sources for x in s['populations']))
   self.assertEqual(next(s for s in sources if s['label']=='Judeu Ashkenazi')['populations'],['Jew_Ashkenazi_Restricted1.HO'] if name in {'Brasil - Imigrantes Supercontrolados (experimental)','Brasil - Sem Imigrantes & Indigena/Judeu Controlado'} else ['Jew_Ashkenazi.HO'])

 def test_known_previous_recipes_migrate_and_custom_native_population_is_preserved(self):
  p=self.panel;old=json.loads((ROOT/'referencias/modelo_v121_historico.json').read_text())['models']
  for name,sources in old.items():
   original=deepcopy(sources)
   self.assertEqual(refresh_latam_sources(p,sources),p.models[name])
   self.assertEqual(validate_config(p,dict(sources=sources))['sources'],p.models[name])
   self.assertEqual(sources,original)
   custom=deepcopy(p.models[name]);s=next(s for s in custom if s['label']=='Indígenas Americanos');s['populations']=['Surui.HO']
   self.assertEqual(refresh_latam_sources(p,custom),custom)

 def test_audit_uses_identical_loci_and_excludes_heldout_cohorts(self):
  a=json.loads((ROOT/'referencias/auditoria_nativos_senegambia_ashkenazi.json').read_text())
  self.assertEqual(a['panel_sha256'],self.panel.manifest['tuscan_subset']['parent_panel_sha256'])
  self.assertEqual(len(a['rows']),60)
  for r in a['rows']:
   self.assertFalse(set(r['excluded']) & {p for s in r['training_sources'] for p in s['populations']})
  for target in {r['target'] for r in a['rows']}:
   rows=[r for r in a['rows'] if r['target']==target]
   self.assertEqual(len({r['loci_sha256'] for r in rows}),1)
   self.assertEqual(len({r['snps'] for r in rows}),1)

 def test_ashkenazi_omission_reports_signed_refit_changes_without_mutation(self):
  before=[dict(source='Judeu Ashkenazi',percent=2),dict(source='Iberian',percent=80),dict(source='Sephardic',percent=18)]
  after=[dict(source='Iberian',percent=83),dict(source='Sephardic',percent=17)]
  saved=deepcopy((before,after));r=ashkenazi_redistribution(before,after)
  self.assertEqual(r['removed_weight'],2)
  self.assertEqual([s['percentage_points'] for s in r['shifts']],[3,-1])
  self.assertEqual((before,after),saved)
  for lang in ['en','es']:self.assertNotEqual(translate(SENEGAMBIA_LABEL,lang),SENEGAMBIA_LABEL)

 def test_ashkenazi_description_discloses_reference_overlap_in_all_locales(self):
  from ancestralidade import reference_description
  p=self.panel;s=p.models[next(iter(p.models))]
  _,_,manifest=p.frequencies(s)
  row=dict(source='Judeu Ashkenazi',percent=2.32)
  original=deepcopy(row)
  for language,fragment in [('pt','Não confirma'),('en','Does not confirm'),('es','No confirma')]:
   self.assertIn(fragment,reference_description(row,dict(reference_manifest=manifest),language))
  self.assertEqual(row,original)
