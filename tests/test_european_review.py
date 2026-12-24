"""Independent loci, observed German support and preservation of imported recipes."""
from copy import deepcopy
from pathlib import Path
import hashlib, io, json, unittest
from unittest.mock import patch
import numpy as np

from ancestralidade import Panel, BRAZIL_CONTROLLED, simulated_raw
from modelos import validate_config, config_bytes
from revisao_europeia import (european_variants, expanded_european_sources, conservative_european_sources,
    compare_european, GERMAN_LABEL, ITALIAN_LABEL, SLAVIC_LABEL)

ROOT=Path(__file__).resolve().parents[1]


class EuropeanReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel=Panel(ROOT/'referencias')

    def test_alternatives_preserve_inputs_and_non_european_sources(self):
        p=self.panel;src=p.models[BRAZIL_CONTROLLED];before=deepcopy(src)
        variants=european_variants(src)
        self.assertEqual(src,before)
        self.assertEqual(len(variants),10)
        for _,sources in variants:
            p.validate_sources(sources)
            self.assertEqual([s for s in sources if s['section']!='Europeu'],
                             [s for s in src if s['section']!='Europeu'])
        revised={s['label']:s for s in variants[6][1]}
        self.assertEqual({label:sum(p.catalog_by_id[x]['n'] for x in revised[label]['populations'])
                          for label in [GERMAN_LABEL,ITALIAN_LABEL,SLAVIC_LABEL]},
                         {GERMAN_LABEL:32,ITALIAN_LABEL:15,SLAVIC_LABEL:26})
        self.assertFalse(any(s['label']=='Judeu Ashkenazi' for s in variants[-1][1]))

    def test_imported_alternatives_keep_all_190_mainland_iberians_and_custom_choices(self):
        p=self.panel
        candidates=[expanded_european_sources(p.models[BRAZIL_CONTROLLED],balanced=x) for x in [False,True]]
        candidates.append(conservative_european_sources(p.models[BRAZIL_CONTROLLED]))
        for src in candidates:
            payload=dict(sources=src,spacing_cm=.03)
            restored=validate_config(p,json.loads(config_bytes(payload)))
            self.assertEqual(restored['sources'],src)
            self.assertEqual(restored['spacing_cm'],.03)
            ib=next(s for s in restored['sources'] if s['label']=='Península Ibérica')
            self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in ib['populations']),190)

    def test_restricted_recipe_restores_italian_references_without_changing_other_sources(self):
        p=self.panel;baseline=p.models[BRAZIL_CONTROLLED]
        expanded=expanded_european_sources(baseline,balanced=True)
        before=deepcopy(expanded)
        restricted=conservative_european_sources(expanded)
        self.assertEqual(expanded,before)
        self.assertEqual([s for s in restricted if s['label']!=ITALIAN_LABEL],
                         [s for s in expanded if s['label']!=ITALIAN_LABEL])
        italian=next(s for s in restricted if s['label']==ITALIAN_LABEL)
        self.assertEqual(italian,next(s for s in baseline if s['label']==ITALIAN_LABEL))
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in italian['populations']),7)

    def test_tuscan_subset_uses_existing_alleles_without_counting_parent_twice(self):
        p=self.panel;child=p.index['Tuscany_Controlled8.DG'];parent=p.index['Tuscany_TSI.DG']
        ac=p.z['ac'].astype(int);called=p.z['called'].astype(int)
        self.assertTrue(np.all(called[:,child]<=called[:,parent]))
        self.assertTrue(np.all(ac[:,child]<=ac[:,parent]))
        self.assertTrue(np.all(2*called[:,child]-ac[:,child]<=2*called[:,parent]-ac[:,parent]))
        src=expanded_european_sources(p.models[BRAZIL_CONTROLLED],balanced=True)
        next(s for s in src if s['label']==ITALIAN_LABEL)['populations'].append('Tuscany_TSI.DG')
        with self.assertRaisesRegex(ValueError,'subamostra'):
            p.validate_sources(src)

    def test_historical_panel_is_reconstructed_byte_for_byte_without_new_subset(self):
        p=self.panel;data=dict(np.load(p.folder/'painel_contagens.npz',allow_pickle=False))
        child=p.index['Tuscany_Controlled8.DG']
        omission=p.index['Jew_Ashkenazi_Omit06.HO']
        extra=[p.index[c['id']] for c in p.manifest['restricted_subsets']['cohorts']]
        for key in ['ac','called']:
            data[key]=np.ascontiguousarray(np.delete(data[key],[child,omission]+extra,axis=1))
        data['populations']=np.delete(data['populations'],[child,omission]+extra)
        content=io.BytesIO();np.savez_compressed(content,**data)
        self.assertEqual(hashlib.sha256(content.getvalue()).hexdigest(),
                         p.manifest['tuscan_subset']['parent_panel_sha256'])

    def test_actual_hmm_fits_share_loci_and_german_supported_pair_requires_calls(self):
        p=self.panel
        raw=b'\n'.join(simulated_raw(p).splitlines()[:3003])+b'\n'
        config=dict(sources=deepcopy(p.models[BRAZIL_CONTROLLED]),build='37',
                    spacing_cm=.02,generations=8,reference_min_coverage=.8)
        before=deepcopy(config)
        result=compare_european(p,raw,config)
        self.assertEqual(config,before)
        self.assertEqual(result['raw_sha256'],hashlib.sha256(raw).hexdigest())
        self.assertEqual(len(result['rows']),10)
        self.assertEqual(len({x['qc']['analyzed_loci_sha256'] for x in result['analyses']}),1)
        self.assertIsNone(result['rows'][5]['ashkenazi'])
        self.assertIsNone(result['rows'][7]['ashkenazi'])
        supported=result['german_supported']
        self.assertIsNotNone(supported)
        self.assertEqual(len({x['qc']['analyzed_loci_sha256'] for x in supported['analyses']}),1)
        for analysis in supported['analyses']:
            metric=next(x for x in analysis['qc']['reference_metrics'] if x['source']==GERMAN_LABEL)
            german=next(x for x in metric['populations'] if x['id']=='German_GSE73996')
            self.assertEqual(german['coverage_percent'],100)
        self.assertIsNone(supported['rows'][1]['ashkenazi'])

    def test_public_audit_excludes_heldout_parents_and_subsets(self):
        audit=json.loads((ROOT/'referencias/auditoria_competicao_europeia.json').read_text())
        self.assertEqual(len(audit['rows']),40)
        for row in audit['rows']:
            self.assertFalse(set(row['excluded']) & {x for s in row['training_sources'] for x in s['populations']})
        for target in {x['target'] for x in audit['rows']}:
            self.assertEqual(len({x['loci_sha256'] for x in audit['rows'] if x['target']==target}),1)
        german=next(x for x in audit['rows'] if x['target']=='German')
        self.assertIn('German_Controlled4_GSE73996',german['excluded'])
        tuscan=next(x for x in audit['rows'] if x['target']=='Toscani in Italia')
        self.assertIn('Tuscany_Controlled8.DG',tuscan['excluded'])

    def test_ui_comparison_preserves_report_and_disables_stale_comparison(self):
        from streamlit.testing.v1 import AppTest
        p=self.panel
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60).run()
        raw=b'\n'.join(simulated_raw(p).splitlines()[:3003])+b'\n'
        at.file_uploader(key='raw_upload_0').set_value(('raw.txt',raw,'text/plain')).run()
        at.selectbox(key='preset').select(BRAZIL_CONTROLLED).run()
        next(b for b in at.button if b.label=='Analisar DNA').click().run(timeout=60)
        self.assertFalse(at.exception)
        original=deepcopy(at.session_state.result)
        diagnostic=dict(rows=[dict(variant='Revisão central sem Ashkenazi',
                        german=1.,italian=2.,slavic=3.,ashkenazi=None,iberian=50.,snps=1000)],
                        german_supported=None,german_supported_error=None)
        with patch('revisao_europeia.compare_european',return_value=diagnostic) as compare:
            next(b for b in at.button if b.label=='Executar comparação europeia').click().run()
            compare.assert_called_once()
        self.assertFalse(at.exception)
        self.assertEqual(at.session_state.result,original)
        self.assertEqual(at.session_state.european_comparison,diagnostic)
        at.text_input(key='sample_name').set_value('Changed').run()
        self.assertTrue(next(b for b in at.button if b.label=='Executar comparação europeia').disabled)
        next(b for b in at.button if b.label=='Limpar esta análise').click().run()
        self.assertIsNone(at.session_state.european_comparison)


if __name__=='__main__':unittest.main()
