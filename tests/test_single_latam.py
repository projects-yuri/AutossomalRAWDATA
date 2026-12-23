"""One Latin American preset, with a mandatory preset Italian reference."""
from copy import deepcopy
from pathlib import Path
import json,unittest
from ancestralidade import Panel
from modelos import refresh_latam_sources,validate_config

ROOT=Path(__file__).resolve().parents[1]

class SingleLatinTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_two_brazil_presets_keep_italian_in_immigrant_profile(self):
        p=self.panel
        self.assertEqual(set(p.models),{'Brasil - Amostra com Imigrantes Recentes','Brasil - Sem Amostras de Imigrantes Recentes','Brasil - Imigrantes Controlados','Amostras imigrantes controladas (Outlier Brasileiros)','Brasil - Imigrantes Supercontrolados (experimental)','Brasil - Sem Imigrantes & Indigena/Judeu Controlado','Cone Sul — Modelo Colonial Padrão','Cone Sul — Modelo Moderno (Imigrantes Controlados)','Turquia e Cáucaso — Referências modernas','Caríbe — Modelo Colonial Padrão','Caríbe — Modelo Moderno (Imigrantes Controlados)','Dominicano','Dominicano - Descendente de Ibéricos Recentes (Criollo)'})
        s=next(s for s in p.models['Brasil - Amostra com Imigrantes Recentes'] if s['label']=='Península Itálica & Mediterrâneo')
        self.assertEqual(s['populations'],['Italian_Lombardy.HO','Italian_Campania.HO'])
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in s['populations']),7)

    def test_old_omission_and_tuscan_config_migrate_to_one_current_preset(self):
        p=self.panel;current=p.models['Brasil - Amostra com Imigrantes Recentes']
        for omit in (True,False):
            old=deepcopy(current)
            from ancestralidade import european_sources,LATAM_IBERIAN_ADDITIONS
            old[0]['populations']=european_sources(p.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS
            next(s for s in old if s['label']=='Judeu Sefardita — MENA & Europa').update(label='Judeu Sefardita — Balcãs',populations=['Sephardic_Bulgaria_GSE21478'])
            if omit:old=[s for s in old if s['label']!='Península Itálica & Mediterrâneo']
            else:next(s for s in old if s['label']=='Península Itálica & Mediterrâneo')['populations']=['Tuscany_TSI.DG']
            next(s for s in old if s['label']=='Península Ibérica')['populations']=[x for x in old[0]['populations'] if not x.startswith(('Spanish_Baleares','Spanish_Eivissa','Spanish_Mallorca','Spanish_Menorca'))]
            original=deepcopy(old)
            self.assertEqual(refresh_latam_sources(p,old),current)
            self.assertEqual(validate_config(p,dict(sources=old))['sources'],current)
            self.assertEqual(old,original)

    def test_reference_only_audit_excludes_held_families_and_preserves_common_snps(self):
        p=self.panel;r=json.loads((ROOT/'referencias/auditoria_especificidade_italiana.json').read_text())
        self.assertRegex(r['panel_sha256'],r'^[a-f0-9]{64}$')  # frozen v1.12 reference-only recipe
        self.assertEqual(len(r['rows']),51)
        for row in r['rows']:
            train={x for s in row['training_sources'] for x in s['populations']}
            self.assertFalse(train & set(row['excluded_populations']))
        for held in {row['held_out'] for row in r['rows']}:
            self.assertEqual(len({row['snps'] for row in r['rows'] if row['held_out']==held}),1)

    def test_previous_session_with_removed_preset_is_upgraded(self):
        from streamlit.testing.v1 import AppTest
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=30)
        old=deepcopy(self.panel.models['Brasil - Amostra com Imigrantes Recentes'])
        old=[s for s in old if s['label']!='Península Itálica & Mediterrâneo']
        at.session_state.sources=old
        at.session_state.preset='América Latina — sem fonte italiana'
        at.session_state.model_version='1.11.0'
        at.run()
        self.assertFalse(at.exception)
        self.assertEqual(at.selectbox(key='preset').value,'Brasil - Sem Amostras de Imigrantes Recentes')
        self.assertEqual(at.session_state.sources,self.panel.models['Brasil - Sem Amostras de Imigrantes Recentes'])
