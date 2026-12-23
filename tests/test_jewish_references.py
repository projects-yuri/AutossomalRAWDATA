"""Reference identity and sensitivity mechanics; no personal ancestry targets."""
from copy import deepcopy
from pathlib import Path
import unittest

from ancestralidade import Panel, SEPHARDIC_MENA_EUROPE_POPULATIONS as JEWISH_POPULATIONS, SEPHARDIC_RECENT_POPULATIONS, BRAZIL_RECENT, BRAZIL_NO_RECENT, SEPHARDIC_INTERMEDIATE_POPULATIONS, simulated_raw
from diagnosticos import jewish_variants, compare_jewish
from modelos import refresh_latam_sources

ROOT=Path(__file__).resolve().parents[1]


class JewishReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_only_jewish_populations_enter_jewish_pools_in_every_preset(self):
        p=self.panel
        for name,sources in list(p.models.items())[:6]:
            p.validate_sources(sources)
            group=next(s for s in sources if s['label']=='Judeu Sefardita — MENA & Europa')
            self.assertEqual(group['populations'],['Turkish_Jew.HO'] if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else SEPHARDIC_INTERMEDIATE_POPULATIONS if name==BRAZIL_NO_RECENT else SEPHARDIC_RECENT_POPULATIONS)
            self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in group['populations']),8 if name=='Brasil - Sem Imigrantes & Indigena/Judeu Controlado' else 20 if name==BRAZIL_NO_RECENT else 14)
            ash=next(s for s in sources if s['label']=='Judeu Ashkenazi')
            self.assertEqual(ash['populations'],['Jew_Ashkenazi_Restricted1.HO'] if name in {'Brasil - Imigrantes Supercontrolados (experimental)','Brasil - Sem Imigrantes & Indigena/Judeu Controlado'} else ['Jew_Ashkenazi.HO'])
            self.assertEqual(p.catalog_by_id['Jew_Ashkenazi.HO']['n'],8)
            druze=[s for s in sources if 'Druze.HO' in s['populations']]
            self.assertEqual(druze,[])

    def test_known_previous_pool_migrates_without_changing_custom_jewish_selection(self):
        current=self.panel.models['Brasil - Amostra com Imigrantes Recentes'];old=deepcopy(current)
        old=[s for s in old if s['label']!='Levante — proxy druso']
        next(s for s in old if s['label']=='Judeu Sefardita — MENA & Europa')['populations'].append('Druze.HO')
        old.append(dict(label='Levante — proxy druso',section='Ásia Ocidental e Norte da África',populations=['Druze.HO']))
        original=deepcopy(old)
        self.assertEqual(refresh_latam_sources(self.panel,old),current)
        self.assertEqual(old,original)
        custom=deepcopy(current)
        next(s for s in custom if s['label']=='Judeu Sefardita — MENA & Europa')['populations']=['Turkish_Jew.HO']
        self.assertEqual(refresh_latam_sources(self.panel,custom),custom)

    def test_comparison_changes_only_jewish_pool_and_ashkenazi_control(self):
        sources=self.panel.models['Brasil - Amostra com Imigrantes Recentes'];original=deepcopy(sources)
        for _,variant in jewish_variants(sources):
            self.panel.validate_sources(variant)
            other=lambda s:[r for r in s if r['label'] not in ('Judeu Sefardita — MENA & Europa','Judeu Ashkenazi')]
            self.assertEqual(other(variant),other(sources))
            self.assertFalse(any('Druze.HO' in s['populations'] for s in variant))
        self.assertEqual(sources,original)
        custom=deepcopy(sources)
        next(s for s in custom if s['label']=='Judeu Sefardita — MENA & Europa')['populations']=['Turkish_Jew.HO']
        with self.assertRaises(ValueError):jewish_variants(custom)

    def test_real_sensitivity_runs_on_identical_snps_and_preserves_main_config(self):
        raw=b'\n'.join(simulated_raw(self.panel).splitlines()[:3003])+b'\n'
        config=dict(sources=deepcopy(self.panel.models['Brasil - Amostra com Imigrantes Recentes']),build='37',
                    spacing_cm=.02,generations=8,reference_min_coverage=.8)
        original=deepcopy(config)
        result=compare_jewish(self.panel,raw,config)
        self.assertEqual(config,original)
        self.assertEqual(len({r['qc']['analyzed_loci_sha256'] for r in result['analyses']}),1)
        self.assertEqual(len(result['rows']),3)
        for r in result['rows']:
            self.assertAlmostEqual(r['jewish_total'],(r['ashkenazi'] or 0)+r['sephardic_mizrahi'])
        self.assertIsNone(result['rows'][2]['ashkenazi'])
        comparable=[r for r in result['rows'] if r['ashkenazi'] is not None]
        for name in ('ashkenazi','sephardic_mizrahi','jewish_total'):
            self.assertEqual(result['sensitivity_range'][name],[min(r[name] for r in comparable),
                                                             max(r[name] for r in comparable)])


if __name__=='__main__':unittest.main()
