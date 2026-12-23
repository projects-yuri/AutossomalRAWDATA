"""French reference separation, conservative Italy and explicit omission control."""
from copy import deepcopy
from _reference_revision_expectations import expected_reference_revision
from pathlib import Path
import hashlib,io,json,unittest
import numpy as np

from ancestralidade import Panel,BRAZIL_NO_RECENT,BRAZIL_RECENT,BRAZIL_CONTROLLED,BRAZIL_OUTLIERS,BRAZIL_RESTRICTED,BRAZIL_NATIVE_JEWISH_CONTROLLED,VERSION
from modelos import validate_config,migrate_preset_sources
from haplogrupos import haplogroup_line
from controle_ashkenazi import ASH_POPULATION,ASH_OMISSION_POPULATION

ROOT=Path(__file__).resolve().parents[1]

class FranceReleaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_france_only_in_fourth_model_and_other_sources_unchanged(self):
        p=self.panel
        previous=json.loads((ROOT/'referencias/modelo_v1260_historico.json').read_text())['models']
        self.assertEqual(list(p.models)[:6],[BRAZIL_NO_RECENT,BRAZIL_RECENT,BRAZIL_CONTROLLED,BRAZIL_OUTLIERS,BRAZIL_RESTRICTED,BRAZIL_NATIVE_JEWISH_CONTROLLED])
        self.assertEqual(p.models[BRAZIL_NO_RECENT],expected_reference_revision(previous[BRAZIL_NO_RECENT]))
        self.assertFalse(any(s['label']=='França' for s in p.models[BRAZIL_NO_RECENT]))
        for name in [BRAZIL_RECENT,BRAZIL_CONTROLLED]:
            groups={s['label']:s for s in p.models[name]}
            self.assertEqual(len(groups),15)
            self.assertNotIn('França',groups)
            self.assertEqual(p.models[name],expected_reference_revision([s for s in previous[name] if s['label']!='França']))
            self.assertEqual(groups['Península Itálica & Mediterrâneo']['populations'],['Italian_Lombardy.HO','Italian_Campania.HO'])
            self.assertEqual(groups['Judeu Ashkenazi']['populations'],[ASH_POPULATION])
        self.assertEqual(p.models[BRAZIL_OUTLIERS],expected_reference_revision(previous[BRAZIL_CONTROLLED]))
        groups={s['label']:s for s in p.models[BRAZIL_OUTLIERS]}
        self.assertEqual(groups['França']['populations'],['French_Brittany.HO'])
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['França']['populations']),9)
        self.assertFalse(set(groups['França']['populations']) & set(groups['Alemanha & Europa Central']['populations']))

    def test_previous_presets_migrate_but_explicit_current_edits_survive(self):
        p=self.panel;old=json.loads((ROOT/'referencias/modelo_v1252_historico.json').read_text())
        for name in [BRAZIL_RECENT,BRAZIL_CONTROLLED]:
            self.assertEqual(validate_config(p,dict(version='1.25.2',sources=old['models'][name]))['sources'],p.models[name])
            current=[deepcopy(s) for s in p.models[name] if s['label']!='França']
            self.assertEqual(validate_config(p,dict(version=VERSION,sources=current))['sources'],current)
            custom=deepcopy(p.models[BRAZIL_OUTLIERS]);next(s for s in custom if s['label']=='França')['populations']=['French.HO']
            self.assertEqual(validate_config(p,dict(version=VERSION,sources=custom))['sources'],custom)

    def test_named_cached_presets_remove_only_france_and_preserve_custom_choices(self):
        p=self.panel;previous=json.loads((ROOT/'referencias/modelo_v1260_historico.json').read_text())['models']
        for name in [BRAZIL_RECENT,BRAZIL_CONTROLLED]:
            old=deepcopy(previous[name])
            self.assertEqual(migrate_preset_sources(p,old,name,'1.26.0'),p.models[name])
            self.assertEqual(old,previous[name])
            custom=deepcopy(old);next(s for s in custom if s['label']=='França')['populations']=['French.HO']
            self.assertEqual(migrate_preset_sources(p,custom,name,'1.26.0'),custom)

    def test_ui_selects_fourth_model_and_migrates_cached_controlled_preset(self):
        from streamlit.testing.v1 import AppTest
        p=self.panel
        previous=json.loads((ROOT/'referencias/modelo_v1260_historico.json').read_text())['models']
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=30)
        at.session_state.sources=deepcopy(previous[BRAZIL_CONTROLLED])
        at.session_state.preset=BRAZIL_CONTROLLED
        at.session_state.model_version='1.26.0'
        at.run();self.assertFalse(at.exception)
        self.assertEqual(at.session_state.sources,p.models[BRAZIL_CONTROLLED])
        for name in [BRAZIL_OUTLIERS,BRAZIL_RECENT,BRAZIL_CONTROLLED,BRAZIL_OUTLIERS]:
            at.selectbox(key='preset').select(name).run()
            self.assertFalse(at.exception)
            self.assertEqual(at.session_state.sources,p.models[name])
        for lang in ['en','es','pt']:
            at.selectbox(key='language').select(lang).run()
            self.assertFalse(at.exception)
            self.assertEqual(at.session_state.sources,p.models[BRAZIL_OUTLIERS])

    def test_omission_is_a_real_subset_and_original_panel_reconstructs_exactly(self):
        p=self.panel;j=p.index[ASH_OMISSION_POPULATION];i=p.index[ASH_POPULATION]
        self.assertEqual(p.catalog_by_id[ASH_OMISSION_POPULATION]['n'],7)
        self.assertEqual(p.catalog_by_id[ASH_OMISSION_POPULATION]['subset_of'],ASH_POPULATION)
        self.assertTrue(np.all(p.z['called'][:,j]<=p.z['called'][:,i]))
        self.assertTrue(np.all(p.z['ac'][:,j]<=p.z['ac'][:,i]))
        data=dict(np.load(p.folder/'painel_contagens.npz',allow_pickle=False))
        for key in ['ac','called']:data[key]=np.ascontiguousarray(np.delete(data[key],[j]+[p.index[c['id']] for c in p.manifest['restricted_subsets']['cohorts']],axis=1))
        data['populations']=np.delete(data['populations'],[j]+[p.index[c['id']] for c in p.manifest['restricted_subsets']['cohorts']])
        content=io.BytesIO();np.savez_compressed(content,**data)
        self.assertEqual(hashlib.sha256(content.getvalue()).hexdigest(),p.manifest['ashkenazi_omission_control']['parent_panel_sha256'])
        sources=deepcopy(p.models[BRAZIL_CONTROLLED]);group=next(s for s in sources if s['label']=='Judeu Ashkenazi')
        group['populations']=[ASH_OMISSION_POPULATION]
        self.assertEqual(validate_config(p,dict(version=VERSION,sources=sources))['sources'],sources)
        group['populations'].append(ASH_POPULATION)
        with self.assertRaisesRegex(ValueError,'subamostra'):p.validate_sources(sources)

    def test_portuguese_haplogroup_labels_and_english_are_language_specific(self):
        example=dict(haplogroups=dict(paternal=dict(haplogroup='R-M269'),maternal=dict(haplogroup='H')))
        self.assertEqual(haplogroup_line(example,'pt'),'Haplogrupo paterno: R-M269 — Haplogrupo materno: H')
        self.assertEqual(haplogroup_line(example,'en'),'Paternal Haplogroup: R-M269 — Maternal Haplogroup: H')

    def test_public_french_italian_controls_share_loci_and_exclude_targets(self):
        d=json.loads((ROOT/'referencias/auditoria_franca_italia_v126.json').read_text())
        self.assertEqual(len(d['rows']),80)
        for row in d['rows']:
            self.assertFalse(set(row['excluded']) & {p for s in row['training_sources'] for p in s['populations']})
        for target in {r['target'] for r in d['rows']}:
            self.assertEqual(len({r['loci_sha256'] for r in d['rows'] if r['target']==target}),1)
        metrics=d['reference_dissimilarity']
        self.assertEqual(len({r['snps'] for r in metrics}),1)
        general=next(r for r in metrics if r['french']=='French.HO' and r['comparison']=='German_GSE73996')
        brittany=next(r for r in metrics if r['french']=='French_Brittany.HO' and r['comparison']=='German_GSE73996')
        self.assertGreater(brittany['hudson_fst'],general['hudson_fst'])

if __name__=='__main__':unittest.main()
