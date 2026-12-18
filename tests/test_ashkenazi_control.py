"""Ashkenazi checks preserve source choices and separate sensitivity from truth."""
from copy import deepcopy
from pathlib import Path
import json,unittest
from unittest.mock import patch
import numpy as np

from ancestralidade import Panel,BRAZIL_CONTROLLED,simulated_raw,reference_description
from modelos import validate_config
from revisao_europeia import conservative_european_sources
from controle_ashkenazi import (ashkenazi_variants,compare_ashkenazi,ashkenazi_leave_one_out_panels,
    ASH_LABEL,ASH_POPULATION,SEPH_LABEL)

ROOT=Path(__file__).resolve().parents[1]


class AshkenaziControlTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel=Panel(ROOT/'referencias')
        cls.sources=conservative_european_sources(cls.panel.models[BRAZIL_CONTROLLED])

    def test_variants_preserve_italian_german_slavic_and_input(self):
        original=deepcopy(self.sources);variants=ashkenazi_variants(self.sources)
        self.assertEqual(self.sources,original);self.assertEqual(len(variants),4)
        for _,sources in variants:
            self.panel.validate_sources(sources)
            self.assertEqual([s for s in sources if s['label'] not in (ASH_LABEL,SEPH_LABEL)],
                             [s for s in original if s['label'] not in (ASH_LABEL,SEPH_LABEL)])
        self.assertFalse(any(s['label']==ASH_LABEL for s in variants[-1][1]))

    def test_real_fits_share_loci_and_never_replace_omission_with_zero(self):
        p=self.panel;raw=b'\n'.join(simulated_raw(p).splitlines()[:3003])+b'\n'
        config=validate_config(p,dict(sources=self.sources));before=deepcopy(config)
        r=compare_ashkenazi(p,raw,config)
        self.assertEqual(config,before)
        self.assertEqual(len(r['rows']),5)
        self.assertEqual(len({a['qc']['analyzed_loci_sha256'] for a in r['analyses']}),1)
        self.assertIsNone(r['rows'][3]['ashkenazi'])
        for row in r['rows']:
            self.assertAlmostEqual(row['jewish_reference_total'],(row['ashkenazi'] or 0)+row['sephardic'])
        included=[x['ashkenazi'] for x in r['rows'][:3]]
        self.assertEqual(r['sensitivity_range'],[min(included),max(included)])

    def test_all_eight_leaveouts_reconstruct_parent_counts_without_filling_calls(self):
        prefix=ROOT.parent/'reference_source/europe_review_ho/plink/ho_merged_plink'
        if not prefix.with_suffix('.bed').exists():self.skipTest('Original public source not bundled with app')
        p=self.panel;j=p.index[ASH_POPULATION]
        summed_a=np.zeros(len(p.z['rsid']),dtype=np.int64);summed_c=summed_a.copy();indices=[]
        for variant,heldout in ashkenazi_leave_one_out_panels(p,prefix):
            self.assertEqual(variant.catalog_by_id[ASH_POPULATION]['n'],7)
            self.assertTrue(variant.manifest['temporary_reference_variant']['parent_counts_verified'])
            self.assertTrue(variant.manifest['temporary_reference_variant']['ignored_source_families_excluded'])
            np.testing.assert_array_equal(variant.z['ac'][:,j]+heldout['dosage'],p.z['ac'][:,j])
            np.testing.assert_array_equal(variant.z['called'][:,j]+heldout['called'],p.z['called'][:,j])
            summed_a+=variant.z['ac'][:,j];summed_c+=variant.z['called'][:,j];indices.append(heldout['index'])
        self.assertEqual(indices,list(range(1,9)))
        np.testing.assert_array_equal(summed_a,7*p.z['ac'][:,j])
        np.testing.assert_array_equal(summed_c,7*p.z['called'][:,j])

    def test_public_audit_excludes_populations_and_each_positive_individual(self):
        d=json.loads((ROOT/'referencias/auditoria_controle_ashkenazi.json').read_text())
        self.assertEqual(len(d['rows']),48)
        for row in d['rows']:
            self.assertFalse(set(row['excluded_populations']) & {p for s in row['training_sources'] for p in s['populations']})
            if row['kind']=='positive_individual_holdout':
                self.assertEqual(row['reference_n'],7)
                self.assertTrue(row['reference_variant']['parent_counts_verified'])
        for target in {r['target'] for r in d['rows']}:
            self.assertEqual(len({r['loci_sha256'] for r in d['rows'] if r['target']==target}),1)
        self.assertEqual(len(d['cohort_audit']),8)

    def test_report_control_notice_does_not_change_percentage(self):
        sources=self.sources;p=self.panel;_,_,manifest=p.frequencies(sources)
        row=dict(source=ASH_LABEL,percent=2.24);before=deepcopy(row)
        result=dict(reference_manifest=manifest,ashkenazi_control={'status':'unconfirmed'})
        for lang,fragment in [('pt','sinal não confirmado'),('en','signal unconfirmed'),('es','señal no confirmada')]:
            self.assertIn(fragment,reference_description(row,result,lang))
        self.assertEqual(row,before)

    def test_ui_keeps_main_result_and_hides_stale_control(self):
        from streamlit.testing.v1 import AppTest
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60).run()
        raw=b'\n'.join(simulated_raw(self.panel).splitlines()[:3003])+b'\n'
        at.file_uploader(key='raw_upload_0').set_value(('raw.txt',raw,'text/plain')).run()
        at.selectbox(key='preset').select(BRAZIL_CONTROLLED).run()
        next(b for b in at.button if b.label=='Analisar DNA').click().run(timeout=60)
        self.assertFalse(at.exception)
        before=deepcopy(at.session_state.result)
        control=dict(rows=[dict(variant='Controle sem referência Ashkenazi',ashkenazi=None,
             sephardic=2.,jewish_reference_total=2.,italian=1.,slavic=1.,snps=1000)])
        with patch('controle_ashkenazi.compare_ashkenazi',return_value=control) as run:
            next(b for b in at.button if b.label=='Executar controle Ashkenazi').click().run()
            run.assert_called_once()
        self.assertFalse(at.exception);self.assertEqual(at.session_state.result,before)
        at.text_input(key='sample_name').set_value('Changed').run()
        self.assertTrue(next(b for b in at.button if b.label=='Executar controle Ashkenazi').disabled)
        next(b for b in at.button if b.label=='Limpar esta análise').click().run()
        self.assertIsNone(at.session_state.ashkenazi_control)


if __name__=='__main__':unittest.main()
