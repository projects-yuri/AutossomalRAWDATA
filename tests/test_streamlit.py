from pathlib import Path
import json, unittest
from copy import deepcopy
from unittest.mock import patch
from streamlit.testing.v1 import AppTest
from ancestralidade import Panel, simulated_raw, read_raw, MAX_RAW_BYTES, european_sources
from modelos import configure_population, validate_config, refresh_latam_sources
from diagnosticos import KENYA, MOZAMBIQUE

ROOT=Path(__file__).resolve().parents[1]


class StreamlitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel=Panel(ROOT/'referencias')
        cls.raw=simulated_raw(cls.panel)

    def app(self):
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60).run()
        self.assertFalse(at.exception)
        return at

    @staticmethod
    def click(at,label):
        next(b for b in at.button if b.label==label).click().run(timeout=60)

    def test_initial_view_and_missing_raw(self):
        at=self.app()
        self.assertEqual(len(at.session_state.sources),12)
        self.assertTrue(next(b for b in at.button if b.label=='Analisar DNA').disabled)
        self.assertIsNone(at.session_state.result)
        self.assertIn(len(self.panel.catalog),[len(df.value) for df in at.dataframe])

    def test_demo_full_analysis_and_stale_result(self):
        at=self.app();self.click(at,'Carregar demonstração')
        self.assertFalse(at.exception)
        self.assertEqual(len(at.session_state.sources),12)
        self.click(at,'Analisar DNA')
        self.assertFalse(at.exception)
        result=at.session_state.result
        self.assertTrue(result['simulation'])
        pt = next(p for p in result['qc']['reference_metrics'][0]['populations']
                  if p['id'] == 'Portugal_GSE129663')
        self.assertTrue(0 < pt['covered_snps'] < result['qc']['n_snps'])
        self.assertTrue(any('Portugal contribuiu em' in c.value for c in at.caption))
        self.assertAlmostEqual(sum(r['percent'] for r in result['rows']),100,places=6)
        self.assertTrue(at.session_state.downloads['ancestralidade.png'].startswith(b'\x89PNG'))
        diagnostic=dict(rows=[dict(variant='Quênia + Moçambique',western_bantu=12.,eastern_bantu=18.,
            bantu_total=30.,ssa_total=35.,snps=result['qc']['n_snps'])])
        original=deepcopy(result)
        with patch('diagnosticos.compare_bantu',return_value=diagnostic) as compare:
            self.click(at,'Executar comparação bantu')
            compare.assert_called_once()
        self.assertFalse(at.exception)
        self.assertEqual(at.session_state.result,original)
        self.assertEqual(at.session_state.bantu_comparison,diagnostic)

        self.assertFalse(next(b for b in at.button if b.label=='Executar comparação judaica').disabled)

        next(t for t in at.text_input if t.label=='Nome no relatório').set_value('Nome alterado').run()
        self.assertTrue(any('análise anterior' in w.value for w in at.warning))
        self.assertTrue(next(b for b in at.button if b.label=='Executar comparação bantu').disabled)
        self.click(at,'Limpar esta análise')
        self.assertIsNone(at.session_state.result)
        self.assertIsNone(at.session_state.demo_raw)
        self.assertIsNone(at.session_state.bantu_comparison)
        self.assertIsNone(at.session_state.jewish_comparison)

    def test_raw_upload_and_separate_session(self):
        at=self.app()
        at.file_uploader(key='raw_upload_0').set_value(('meu_raw.txt',self.raw,'text/plain')).run()
        next(s for s in at.selectbox if s.label=='Modelo pronto').select('Brasil - Amostra com Imigrantes Recentes').run()
        self.click(at,'Carregar modelo');self.click(at,'Analisar DNA')
        self.assertFalse(at.exception)
        self.assertIsNotNone(at.session_state.result)
        self.assertFalse(at.session_state.result.get('simulation',False))
        other=self.app()
        self.assertIsNone(other.session_state.result)
        self.assertIsNone(other.session_state.downloads)

    def test_model_import_and_population_choice(self):
        at=self.app()
        next(s for s in at.selectbox if s.label=='Versão do genoma').select('38').run()
        payload=validate_config(self.panel,dict(sources=self.panel.models['Brasil - Amostra com Imigrantes Recentes'],spacing_cm=.05))
        at.file_uploader(key='model_upload').set_value(('modelo.json',json.dumps(payload).encode(),'application/json')).run()
        self.click(at,'Aplicar modelo importado')
        self.assertFalse(at.exception)
        self.assertEqual(len(at.session_state.sources),15)
        self.assertEqual(at.session_state.spacing_cm,.05)
        self.assertEqual(at.session_state.build,'37')
        at.selectbox(key='known_pop').select('Japanese.HO')
        at.selectbox(key='known_target').select(0)
        self.click(at,'Aplicar população')
        self.assertFalse(at.exception)
        self.assertEqual(at.session_state.sources[0]['populations'],['Japanese.HO'])

    def test_migrate_previous_latin_model_and_clear_stale_results(self):
        current=deepcopy(self.panel.models['Brasil - Amostra com Imigrantes Recentes'])
        previous_broad=deepcopy(current)
        next(s for s in previous_broad if s['label']=='Alemanha & Europa Central')['label']='Broadly European'
        self.assertEqual(refresh_latam_sources(self.panel,previous_broad),current)
        v153=deepcopy(current)
        next(s for s in v153 if s['label']=='Golfo da Guiné')['label']='Costa da Mina'
        self.assertEqual(refresh_latam_sources(self.panel,v153),current)
        v152=deepcopy(current)
        next(s for s in v152 if s['label']=='Bantos Orientais')['populations']=KENYA+MOZAMBIQUE
        previous152=deepcopy(v152)
        self.assertEqual(refresh_latam_sources(self.panel,v152),current)
        self.assertEqual(v152,previous152)
        old=deepcopy(current)
        old=[s for s in old if s['label'] not in ('Península Itálica & Mediterrâneo','Judeu Ashkenazi')]
        next(s for s in old if s['label']=='Bantos Ocidentais')['populations']=['Kongo.DG','Semo2019_Umbundu']
        jewish=next(s for s in old if s['label']=='Judeu Sefardita — MENA & Europa')
        jewish.update(label='Judeu sefardita — proxy judaico amplo',populations=['Jew_Ashkenazi.HO','Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO'])
        next(s for s in old if s['label']=='Golfo da Guiné')['populations']=['Yoruba.HO','Igbo.DG']
        old[0]=european_sources(self.panel.catalog)[0]
        old[0]['label']='Ibérico — Peninsular'
        next(s for s in old if s['label']=='Alemanha & Europa Central')['populations']=sorted(p['id'] for p in self.panel.catalog if p['region']=='Europeu' and not p.get('subset_of')
            and p['id'] != 'Portugal_GSE129663'
            and not p['id'].startswith(('Spanish_','Canary2018_','IberiaV66_','English_','EnglishV66_'))
            and p['id'] not in ['Basque_Spanish.HO','Basque.HO','IBS_CanaryIslands.HO','Jew_Ashkenazi.HO'])
        old.insert(1,dict(label='Ibérico — Atlântico',section='Europeu',
            populations=[p['id'] for p in self.panel.catalog if p['id'].startswith('Canary2018_')]))
        original=deepcopy(old)
        self.assertEqual(refresh_latam_sources(self.panel,old),current)
        self.assertEqual(old,original)
        previous=deepcopy(old)
        del previous[1]
        previous[0]['label']='Península Ibérica'
        self.assertEqual(refresh_latam_sources(self.panel,previous),current)
        v161=deepcopy(current)
        next(s for s in v161 if s['label']=='Alemanha & Europa Central').update(
            label='Outros Europeus — Norte/Central',populations=['English_Cornwall.HO','English_Kent.HO',
            'EnglishV66_English','EnglishV66_Cornwall','EnglishV66_Kent','EnglishV66_Cornwall_Devon'])
        next(s for s in v161 if s['label']=='Península Itálica & Mediterrâneo').update(
            label='Mediterrâneo',populations=['Italian_North.HO','Italian_Calabria.HO','Sicilian.HO'])
        self.assertEqual(refresh_latam_sources(self.panel,v161),current)
        v142=deepcopy(previous)
        v142[0]=deepcopy(current[0])
        next(s for s in v142 if s['label']=='Alemanha & Europa Central')['populations']=['English_Cornwall.HO','English_Kent.HO','French.HO','French_Brittany.HO','Orcadian.HO','Norwegian.HO','Icelandic.HO']
        self.assertEqual(refresh_latam_sources(self.panel,v142),current)
        v150=deepcopy(current)
        v150=[s for s in v150 if s['label']!='Judeu Ashkenazi']
        next(s for s in v150 if s['label']=='Península Itálica & Mediterrâneo')['populations']=['Greek.HO','Greek_Central_Macedonia.HO','Greek_WGA.HO','Italian_North.HO','Italian_Calabria.HO','Sicilian.HO']
        next(s for s in v150 if s['label']=='Golfo da Guiné')['populations']=['Yoruba.HO','Igbo.DG']
        next(s for s in v150 if s['label']=='Judeu Sefardita — MENA & Europa').update(label='Judeu sefardita — proxy judaico amplo',populations=['Jew_Ashkenazi.HO','Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO','Moroccan_Jew.HO','Tunisian_Jew.HO'])
        self.assertEqual(refresh_latam_sources(self.panel,v150),current)
        custom=deepcopy(old)
        custom[0]['populations']=['Spanish_Galicia.HO']
        self.assertEqual(refresh_latam_sources(self.panel,custom),custom)
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=60)
        at.session_state.sources=old
        at.session_state.model_version='1.4.0'
        at.session_state.language='es'
        at.session_state.demo_raw=self.raw
        at.session_state.result={'stale':True}
        at.session_state.downloads={'stale':True}
        at.session_state.result_fingerprint='old'
        at.run()
        self.assertFalse(at.exception)
        self.assertEqual(at.session_state.sources,current)
        self.assertIsNone(at.session_state.result)
        self.assertIsNone(at.session_state.downloads)
        self.assertIsNone(at.session_state.result_fingerprint)
        self.assertEqual(at.session_state.language,'es')
        self.assertEqual(at.session_state.demo_raw,self.raw)

    def test_group_editing_and_filters(self):
        p=self.panel;sources=next(iter(p.models.values()))
        result=configure_population(p,sources,'Surui.HO','add')
        pops=[pop for source in result for pop in source['populations']]
        self.assertEqual(pops.count('Surui.HO'),1)
        with self.assertRaises(ValueError):
            validate_config(p,dict(sources=result,build='38'))
        raw=b'rs1 1 100 AG\nrs2 1 101 CC\n'
        lookup,qc=read_raw(raw,allowed_loci={('rs1',1,100)})
        self.assertEqual(len(lookup),1)
        self.assertEqual(qc['outside_reference_panel'],1)


if __name__=='__main__':unittest.main(verbosity=2)
