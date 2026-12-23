"""Public tree profiles, missing alleles and build declarations; no private RAWs."""
from pathlib import Path
import hashlib,json,unittest
from haplogrupos import reference,paternal_markers,lineage_path,estimate_haplogroups,paternal_build38_map,map_paternal_build38
class PaternalBuild38Tests(unittest.TestCase):
 def test_pinned_unique_one_to_one_mapping_and_checksums(self):
  rows=reference('y38')['markers'];self.assertGreater(len(rows),190000)
  self.assertEqual(len(rows),len({r[0] for r in rows}));self.assertEqual(len(rows),len({r[1] for r in rows}))
  self.assertTrue(all(2649520<r[1]<59034050 and r[2]!=r[3] for r in rows))
  for source in reference('y38')['source_files']:self.assertIn('063f17e5882a9b85179bac8c229153f57cb51a8f',source['url'])
 def test_public_profiles_resolve_without_using_hg38_positions_as_hg19(self):
  data=reference('yfull');markers=paternal_markers('yfull');mapping=paternal_build38_map()
  for name in ['B-M8633','E-M2','R-M269']:
   with self.subTest(name=name):
    node=next(i for i,n in enumerate(data['nodes']) if n[0]==name);path=set(lineage_path(data['nodes'],node))
    calls={p38:rows[0][1] if any(r[2] in path for r in rows) else rows[0][0] for p38,(p37,anc,der) in mapping.items() if (rows:=markers.get(p37))}
    text='# genome build 38\n'+'\n'.join(f'rs{i} Y {pos} {allele}' for i,(pos,allele) in enumerate(calls.items()))
    result=estimate_haplogroups(text)
    self.assertEqual(result['paternal']['haplogroup'],name)
    self.assertEqual(result['paternal']['input_build'],'38')
    self.assertEqual(result['paternal']['qc']['mapped_positions'],len(calls))
    self.assertEqual(result['maternal']['status'],'insufficient_data')
 def test_missing_unknown_and_nonmatching_alleles_never_become_reference(self):
  p38,(p37,anc,der)=next(iter(paternal_build38_map().items()));wrong=next(x for x in 'ACGT' if x not in (anc,der))
  converted,qc=map_paternal_build38({p38:wrong,1:'A'});self.assertEqual(converted,{})
  self.assertEqual(qc['unmapped_positions'],1);self.assertEqual(qc['incompatible_allele_positions'],1)
  self.assertEqual(estimate_haplogroups('rs1 Y 1 A',build='38')['paternal']['status'],'insufficient_data')
  self.assertEqual(estimate_haplogroups('# build 37\n',build='38')['paternal']['status'],'unsupported_build')
  self.assertEqual(estimate_haplogroups('# build 37\n# build 38')['paternal']['status'],'unsupported_build')
  self.assertEqual(estimate_haplogroups('',build='38',simulation=True)['paternal']['status'],'simulation')

 def test_standalone_ui_survives_rerun_without_autosomal_result(self):
  from streamlit.testing.v1 import AppTest
  root=Path(__file__).resolve().parents[1]
  at=AppTest.from_file(str(root/'app.py'),default_timeout=30).run()
  self.assertTrue(at.button(key='lineage_only_run').disabled)
  at.radio(key='input_mode').set_value('Demonstração').run()
  at.selectbox(key='build').select('38').run()
  self.assertFalse(at.button(key='lineage_only_run').disabled)
  at.button(key='lineage_only_run').click().run();self.assertFalse(at.exception)
  self.assertIsNone(at.session_state.result)
  self.assertEqual(at.session_state.lineage_only_result['lineages']['paternal']['status'],'simulation')
  at.selectbox(key='language').select('en').run();self.assertFalse(at.exception)
  self.assertTrue(any('Paternal Haplogroup' in r.value for r in at.markdown))
  at.selectbox(key='build').select('37').run()
  self.assertFalse(any('Paternal Haplogroup' in r.value for r in at.markdown))
