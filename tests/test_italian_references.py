"""Whole geographic cohort selection and Druze-free model migration."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from ancestralidade import Panel, render_html
from modelos import refresh_latam_sources, validate_config

ROOT=Path(__file__).resolve().parents[1]


class ItalianReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_entire_tuscan_cohort_is_used_without_ancestry_based_selection(self):
        p=self.panel;record=p.catalog_by_id['Tuscany_TSI.DG']
        self.assertEqual(record['original_population'],'Tuscany.DG')
        self.assertEqual(record['n'],107)
        self.assertEqual(record['deduplication']['original_family_n'],107)
        self.assertEqual(record['deduplication']['excluded_duplicate_n'],0)
        for sources in [p.models['Brasil - Amostra com Imigrantes Recentes']]:
            p.validate_sources(sources)
            italian=next(s for s in sources if s['label']=='Península Itálica & Mediterrâneo')
            self.assertEqual(italian['populations'],['Italian_Lombardy.HO','Italian_Campania.HO'])
            self.assertFalse(any('Druze.HO' in s['populations'] for s in sources))

    def test_old_southern_pool_and_separate_druze_control_migrate_on_import(self):
        current=self.panel.models['Brasil - Amostra com Imigrantes Recentes'];old=deepcopy(current)
        next(s for s in old if s['label']=='Península Itálica & Mediterrâneo')['populations']=['Italian_Calabria.HO','Sicilian.HO']
        old.append(dict(label='Levante — proxy druso',section='Ásia Ocidental e Norte da África',populations=['Druze.HO']))
        original=deepcopy(old)
        self.assertEqual(refresh_latam_sources(self.panel,old),current)
        self.assertEqual(validate_config(self.panel,dict(sources=old))['sources'],current)
        self.assertEqual(old,original)

    def test_reference_description_discloses_recent_origin_limit_in_each_language(self):
        p=self.panel;s=next(s for s in p.models['Brasil - Amostra com Imigrantes Recentes'] if s['label']=='Península Itálica & Mediterrâneo')
        result=dict(name='Example',rows=[dict(source=s['label'],section=s['section'],percent=10,
            reference_n=24,populations=s['populations'])],warnings=[],qc=dict(n_snps=1000,n_chromosomes=22),
            reference_manifest=[dict(**s,n=24,population_details=[p.catalog_by_id[x] for x in s['populations']])])
        for language,note in [('pt','não comprova origem italiana recente'),
                              ('en','does not establish recent Italian origins'),
                              ('es','no demuestra un origen italiano reciente')]:
            self.assertIn(note,render_html(result,language))

    def test_public_frequency_comparison_uses_identical_reference_loci(self):
        report=json.loads((ROOT/'referencias/auditoria_italiana.json').read_text())
        self.assertRegex(report['panel_sha256'],r'^[a-f0-9]{64}$')  # frozen historical comparison
        self.assertEqual(len(report['rows']),9)
        self.assertEqual(len({r['snps'] for r in report['rows']}),1)
        self.assertTrue(all(r['snps']>200 for r in report['rows']))


if __name__=='__main__':unittest.main()
