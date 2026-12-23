from copy import deepcopy
from pathlib import Path
import json,sys,unittest
import numpy as np
from ancestralidade import (Panel,BRAZIL_NO_RECENT,SEPHARDIC_MENA_EUROPE_LABEL,
 SEPHARDIC_INTERMEDIATE_POPULATIONS,SEPHARDIC_RECENT_POPULATIONS,NORTH_AFRICAN_EXPANDED_POPULATIONS,MANDENKA_SUBSET)
from modelos import validate_config
from diagnosticos import jewish_variants,senegambia_variants
ROOT=Path(__file__).resolve().parents[1]
class IntermediateReferenceProfileTests(unittest.TestCase):
 @classmethod
 def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')
 def test_only_model_one_expands_jewish_and_north_african_cohorts(self):
  p=self.panel
  for name,sources in list(p.models.items())[:6]:
   g={s['label']:s for s in sources};p.validate_sources(sources)
   jpops=['Turkish_Jew.HO'] if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else SEPHARDIC_INTERMEDIATE_POPULATIONS if name==BRAZIL_NO_RECENT else SEPHARDIC_RECENT_POPULATIONS
   self.assertEqual(g[SEPHARDIC_MENA_EUROPE_LABEL]['populations'],jpops)
   self.assertEqual(g['Norte da África']['populations'],['Moroccan.HO','Mozabite_Controlled3.HO','Algerian_Controlled3.HO'])
   previous=deepcopy(sources)
   north=next(s for s in previous if s['label']=='Norte da África');north['populations']=NORTH_AFRICAN_EXPANDED_POPULATIONS.copy();north.pop('optional_populations',None)
   self.assertEqual(validate_config(p,dict(sources=previous))['sources'],sources)
   self.assertEqual(g['Senegâmbia & Mandingas']['populations'],[MANDENKA_SUBSET])
   self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in jpops),8 if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else 20 if name==BRAZIL_NO_RECENT else 14)
 def test_subset_is_actual_observed_counts_and_parent_overlap_is_rejected(self):
  p=self.panel;i=p.index[MANDENKA_SUBSET];j=p.index['Mandenka.HO']
  ac=p.z['ac'].astype(int);c=p.z['called'].astype(int)
  self.assertEqual(p.catalog_by_id[MANDENKA_SUBSET]['n'],8)
  self.assertTrue(p.manifest['mandenka_subset']['parent_counts_verified'])
  self.assertTrue(np.all(ac[:,i]<=ac[:,j]));self.assertTrue(np.all(c[:,i]<=c[:,j]))
  self.assertTrue(np.all(2*c[:,i]-ac[:,i]<=2*c[:,j]-ac[:,j]))
  src=deepcopy(p.models[BRAZIL_NO_RECENT]);src.append(dict(label='Parent',section='Subsaariano',populations=['Mandenka.HO']))
  with self.assertRaisesRegex(ValueError,'subamostra'):p.validate_sources(src)
 def test_fixed_subset_selection_and_preserved_configuration(self):
  sys.path.insert(0,str(ROOT/'scripts'))
  try:
   from extend_mandenka_subset import select_ids
   ids=['reference'+str(i)+'.HO' for i in range(17)]
   self.assertEqual(select_ids(ids),select_ids(ids[::-1]));self.assertEqual(len(set(select_ids(ids))),8)
  finally:sys.path.pop(0)
  p=self.panel;old=json.loads((ROOT/'referencias/modelo_v123_historico.json').read_text())['models']
  for name,src in list(p.models.items())[:6]:
   self.assertEqual(validate_config(p,dict(sources=src))['sources'],src)
   if name in old:self.assertEqual(validate_config(p,dict(sources=old[name]))['sources'],src)
  custom=deepcopy(p.models[BRAZIL_NO_RECENT]);north=next(s for s in custom if s['label']=='Norte da África');north['populations']=['Mozabite.HO'];north.pop('optional_populations',None)
  self.assertEqual(validate_config(p,dict(sources=custom))['sources'],custom)
 def test_intermediate_diagnostics_include_compact_broad_and_original_cohort(self):
  p=self.panel;src=p.models[BRAZIL_NO_RECENT];saved=deepcopy(src)
  j=jewish_variants(src);self.assertEqual(len(j),4)
  self.assertEqual([sum(p.catalog_by_id[x]['n'] for x in next(s for s in ss if s['label']==SEPHARDIC_MENA_EUROPE_LABEL)['populations']) for _,ss in j],[20,36,20,14])
  v=senegambia_variants(src);self.assertEqual(len(v),4)
  for _,ss in j+v:p.validate_sources(ss)
  self.assertEqual(next(s for s in v[-1][1] if s['label']=='Senegâmbia & Mandingas')['populations'],['Mandenka.HO'])
  self.assertEqual(src,saved)
 def test_public_candidates_share_loci_and_exclude_target_cohorts(self):
  a=json.loads((ROOT/'referencias/auditoria_sefardita_intermediaria_na_v124.json').read_text())
  self.assertEqual(a['panel_sha256'],self.panel.manifest['tuscan_subset']['parent_panel_sha256']);self.assertEqual(len(a['rows']),108)
  for r in a['rows']:self.assertFalse(set(r['excluded_populations'])&{p for s in r['training_sources'] for p in s['populations']})
  for target in {r['target'] for r in a['rows']}:self.assertEqual(len({r['loci_sha256'] for r in a['rows'] if r['target']==target}),1)
