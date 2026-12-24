from copy import deepcopy
from pathlib import Path
import json,unittest
import numpy as np
from ancestralidade import Panel,IBERIAN_PENINSULAR_LABEL,SEPHARDIC_RECENT_POPULATIONS,SEPHARDIC_INTERMEDIATE_POPULATIONS,BRAZIL_NO_RECENT,SEPHARDIC_MENA_EUROPE_LABEL,simulated_raw
from modelos import validate_config
from diagnosticos import senegambia_variants,compare_senegambia
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]
class RegionalCompetitionReviewTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')
 def test_previous_labels_normalize_without_changing_iberian_data(self):
  p=self.panel
  for sources in list(p.models.values())[:6]:
   old=deepcopy(sources);old[0]['label']='Ibéricos Peninsulares — Portugal & Espanha'
   original=deepcopy(old);restored=validate_config(p,dict(sources=old))['sources']
   self.assertEqual(restored,sources);self.assertEqual(old,original)
   for a,b in zip(p.frequencies(old)[:2],p.frequencies(sources)[:2]):np.testing.assert_array_equal(a,b)
  self.assertEqual(IBERIAN_PENINSULAR_LABEL,'Península Ibérica')
  self.assertEqual(translate(IBERIAN_PENINSULAR_LABEL,'en'),'Peninsular Iberian')
 def test_all_presets_use_compact_jewish_core_and_old_broad_recipes_migrate(self):
  p=self.panel;old=json.loads((ROOT/'referencias/modelo_v122_historico.json').read_text())['models']
  for name,sources in list(p.models.items())[:6]:
   group=next(s for s in sources if s['label']==SEPHARDIC_MENA_EUROPE_LABEL)
   self.assertEqual(group['populations'],['Turkish_Jew.HO'] if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else SEPHARDIC_INTERMEDIATE_POPULATIONS if name==BRAZIL_NO_RECENT else SEPHARDIC_RECENT_POPULATIONS)
   self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in group['populations']),8 if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else 20 if name==BRAZIL_NO_RECENT else 14)
   self.assertEqual(group.get('optional_populations',[]),[] if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else ['Sephardic_Bulgaria_GSE21478'])
   if name in old:self.assertEqual(validate_config(p,dict(sources=old[name]))['sources'],sources)
 def test_senegambia_controls_do_not_mutate_main_sources(self):
  p=self.panel;src=next(iter(p.models.values()));original=deepcopy(src)
  variants=senegambia_variants(src);self.assertEqual(len(variants),4)
  for _,sources in variants:p.validate_sources(sources)
  self.assertEqual(src,original)
  self.assertEqual(variants[0][1],src)
  self.assertFalse(any(x.startswith('Mandenka') for s in variants[1][1] for x in s['populations']))
  self.assertEqual(variants[2][1][-1]['populations'],['Mende.HO','Mende.DG'])
 def test_real_comparisons_share_loci_and_preserve_main_config(self):
  p=self.panel;raw=b'\n'.join(simulated_raw(p).splitlines()[:3003])+b'\n'
  config=dict(sources=deepcopy(next(iter(p.models.values()))),build='37',spacing_cm=.02,generations=8,reference_min_coverage=.8)
  before=deepcopy(config);r=compare_senegambia(p,raw,config)
  self.assertEqual(config,before)
  self.assertEqual(len({x['qc']['analyzed_loci_sha256'] for x in r['analyses']}),1)
  self.assertIsNone(r['rows'][1]['senegambia']);self.assertIsNone(r['rows'][0]['mende'])
 def test_public_review_excludes_heldouts_and_uses_identical_loci(self):
  a=json.loads((ROOT/'referencias/auditoria_competicao_regional_v123.json').read_text())
  self.assertEqual(len(a['rows']),60)
  for r in a['rows']:self.assertFalse(set(r['excluded'])&{p for s in r['training_sources'] for p in s['populations']})
  for target in {r['target'] for r in a['rows']}:
   self.assertEqual(len({r['loci_sha256'] for r in a['rows'] if r['target']==target}),1)
