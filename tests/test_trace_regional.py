"""Trace, genuine regional reference support and missing-reference semantics."""
from pathlib import Path
from copy import deepcopy
import csv,io,json,sys,tempfile,unittest,zipfile
import numpy as np
from ancestralidade import Panel,report_sections,report_rows,render_html,export_result,percent,analyze,simulated_raw
from modelos import refresh_latam_sources
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from import_bulgarian_sephardic import ab_dosage,sample_calls

ROOT=Path(__file__).resolve().parents[1]

class TraceRegionalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_nonpalindromic_ab_conversion_is_complement_invariant(self):
        complement=str.maketrans('ACGT','TGCA')
        for pair in [('A','C'),('A','G'),('T','C'),('T','G')]:
            for a,b in [pair,pair[::-1]]:
                self.assertEqual(ab_dosage('AA',a,b),2 if a in 'AT' else 0)
                self.assertEqual(ab_dosage('BB',a,b),0 if a in 'AT' else 2)
                self.assertEqual(ab_dosage('AB',a,b),1)
                for call in ('AA','AB','BB'):
                    self.assertEqual(ab_dosage(call,a,b),ab_dosage(call,a.translate(complement),b.translate(complement)))
        for a,b in [('A','T'),('C','G'),('A','A'),('I','D')]:
            self.assertEqual(ab_dosage('AA',a,b),-1)
        self.assertEqual(ab_dosage('NC','A','C'),-1)

    def test_unknown_and_untyped_calls_remain_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'sample.soft'
            path.write_text('!Sample_geo_accession = TEST\n!Sample_title = sephardic14bul Human610\n!Sample_platform_id = GPL8887\n!sample_table_begin\nID_REF\tVALUE\nrs1\tAA\nrs2\tNC\n!sample_table_end\n')
            calls=sample_calls(path,'TEST',{'rs1':0,'rs2':1,'rs3':2},[('A','C')]*3)
            np.testing.assert_array_equal(calls,[2,-1,-1])

    def test_regional_sources_use_actual_cohorts_without_island_or_ancient_proxies(self):
        p=self.panel;s={s['label']:s for s in p.models['Brasil - Amostra com Imigrantes Recentes']}
        self.assertNotIn('IBS_CanaryIslands.HO',s['Península Ibérica']['populations'])
        self.assertEqual(s['Península Itálica & Mediterrâneo']['populations'],['Italian_North.HO','Italian_Campania.HO'])
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in s['Povos Eslavos & Polacos']['populations']),26)
        self.assertEqual(p.catalog_by_id['Polish.DG']['n'],1)
        self.assertEqual(s['Judeu Sefardita — MENA & Europa']['populations'],['Turkish_Jew.HO','Libyan_Jew.HO','Jew_Libyan.HO','Moroccan_Jew.HO','Jew_Moroccan.HO','Tunisian_Jew.HO','Sephardic_Bulgaria_GSE21478'])
        self.assertNotIn('Judeu Sefardita — Ibéria',s)
        meta=p.manifest['bulgarian_sephardic_extension'];self.assertEqual(meta['n'],6)
        self.assertEqual(len(meta['sample_sha256']),6)
        j=p.index['Sephardic_Bulgaria_GSE21478']
        self.assertEqual(int(p.z['called'][:,j].max()),6)
        self.assertTrue(np.any(p.z['called'][:,j]==0))

    def test_previous_model_migration_adds_slavic_and_real_balkan_references(self):
        from ancestralidade import JEWISH_POPULATIONS
        p=self.panel;current=p.models['Brasil - Amostra com Imigrantes Recentes'];old=deepcopy(current)
        old=[s for s in old if s['label']!='Povos Eslavos & Polacos']
        from ancestralidade import european_sources,LATAM_IBERIAN_ADDITIONS
        old[0]['label']='Ibérico';old[0]['populations']=european_sources(p.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS+['IBS_CanaryIslands.HO']
        next(s for s in old if s['label']=='Península Itálica & Mediterrâneo')['populations']=['Italian_North.HO','Italian_North_Additional.DG']
        next(s for s in old if s['label']=='Judeu Sefardita — MENA & Europa').update(label='Judeu Sefardita/Mizharim',populations=JEWISH_POPULATIONS.copy(),section='Ásia Ocidental e Norte da África')
        original=deepcopy(old);self.assertEqual(refresh_latam_sources(p,old),current);self.assertEqual(old,original)

    def test_trace_threshold_totals_and_exports_preserve_original_ancestry(self):
        entries=[('Main','Europeu',98.49999),('Small EU','Europeu',.3),('Small SSA','Subsaariano',.2),
                 ('Boundary','Ásia Oriental',1.),('Dust','Europeu',.00001)]
        pop=self.panel.catalog_by_id['Spanish_Galicia.HO']
        rows=[dict(source=n,section=s,percent=v,reference_n=pop['n'],populations=[pop['id']]) for n,s,v in entries]
        r=dict(name='Example',rows=rows,warnings=[],qc=dict(n_snps=1000,n_chromosomes=22),
            reference_manifest=[dict(label=n,section=s,populations=[pop['id']],n=pop['n'],population_details=[pop]) for n,s,_ in entries],
            config=dict(sources=[]),chromosomes=[])
        original=deepcopy(r);sections=report_sections(r)
        self.assertEqual([s[0] for s in sections],['Europeu','Ásia Oriental','Trace'])
        self.assertAlmostEqual(sum(s[3] for s in sections),100,places=8)
        self.assertEqual([x['source'] for x in sections[-1][2]],['Small EU','Small SSA'])
        self.assertEqual(percent(.4999),'<0,50%');self.assertEqual(percent(1.),'1,00%')
        self.assertEqual(report_rows(r)[-1]['report_section'],'Trace')
        with tempfile.TemporaryDirectory() as tmp:
            zpath=export_result(r,Path(tmp)/'result')
            with zipfile.ZipFile(zpath) as z:
                self.assertEqual(json.loads(z.read('resultado.json'))['rows'],rows)
                records=list(csv.DictReader(io.StringIO(z.read('percentuais.csv').decode())))
                item=next(x for x in records if x['source']=='Small SSA')
                self.assertEqual(item['section'],'Subsaariano');self.assertEqual(item['report_section'],'Trace')
        self.assertEqual(r,original)

    def test_combined_sephardic_source_has_no_separate_iberian_placeholder(self):
        p=self.panel;raw=b'\n'.join(simulated_raw(p).splitlines()[:3003])+b'\n'
        r=analyze(p,raw,p.models['Brasil - Amostra com Imigrantes Recentes'])
        self.assertNotIn('Judeu Sefardita — Ibéria',{x['source'] for x in r['rows']})
        self.assertEqual(r['unavailable_references'],[])
        self.assertIn('Sephardic Jewish',render_html(r,'en'))
