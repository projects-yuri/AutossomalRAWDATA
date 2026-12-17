"""Regional identity, missing-data semantics and public held-out audit integrity."""
from copy import deepcopy
from pathlib import Path
import json,unittest
import numpy as np
from ancestralidade import (Panel,BRAZIL_NO_RECENT,BRAZIL_RECENT,SEPHARDIC_MENA_EUROPE_LABEL,
    IBERIAN_BASQUE_LABEL,IBERIAN_GALICIA_LABEL,IBERIAN_CONTINENTAL_LABEL,IBERIAN_CANARY_LABEL,
    european_sources,LATAM_IBERIAN_ADDITIONS,unavailable_iberian_references,render_html,percent)
from modelos import validate_config
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]

class IberianRegionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_spanish_cohorts_partition_previous_pool_and_canary_cohorts_do_not_overlap(self):
        p=self.panel;sources=p.models[BRAZIL_NO_RECENT];g={s['label']:s for s in sources}
        self.assertEqual(g[IBERIAN_BASQUE_LABEL]['populations'],['Basque_Spanish.HO'])
        self.assertEqual(set(g[IBERIAN_GALICIA_LABEL]['populations']),{'Spanish_Galicia.HO','IberiaV66_Galicia'})
        mainland=[x for label in (IBERIAN_BASQUE_LABEL,IBERIAN_GALICIA_LABEL,IBERIAN_CONTINENTAL_LABEL) for x in g[label]['populations']]
        self.assertEqual(set(mainland),set(european_sources(p.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS))
        self.assertEqual(len(mainland),len(set(mainland)))
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in mainland),220)
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in g[IBERIAN_CANARY_LABEL]['populations']),416)
        self.assertFalse(any(x=='IBS_CanaryIslands.HO' for s in sources for x in s['populations']))

    def test_previous_full_nonimmigrant_model_migrates_but_custom_iberian_pool_does_not(self):
        p=self.panel;current=p.models[BRAZIL_NO_RECENT]
        old=[dict(label='Península Ibérica',section='Europeu',populations=european_sources(p.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS)]
        old += [deepcopy(s) for s in current if not s['label'].startswith(('Ibérico Penínsular','Ibérico Atlântico'))]
        self.assertEqual(validate_config(p,dict(sources=old))['sources'],current)
        old[0]['populations']=['Spanish_Andalucia.HO']
        self.assertEqual(validate_config(p,dict(sources=old))['sources'],old)

    def test_old_immigrant_pool_reduces_only_sephardic_cohorts(self):
        from ancestralidade import SEPHARDIC_MENA_EUROPE_POPULATIONS
        p=self.panel;current=p.models[BRAZIL_RECENT];old=deepcopy(current)
        group=next(s for s in old if s['label']==SEPHARDIC_MENA_EUROPE_LABEL)
        group['populations']=SEPHARDIC_MENA_EUROPE_POPULATIONS.copy();group.pop('optional_populations',None)
        self.assertEqual(validate_config(p,dict(sources=old))['sources'],current)
        _,coverage,_=p.frequencies(current)
        j=next(i for i,s in enumerate(current) if s['label']==SEPHARDIC_MENA_EUROPE_LABEL)
        turkey=p.z['called'][:,p.index['Turkish_Jew.HO']]/8
        np.testing.assert_array_equal(coverage[:,j],turkey)
        self.assertTrue(np.any((coverage[:,j]>=.8)&(p.z['called'][:,p.index['Sephardic_Bulgaria_GSE21478']]==0)))

    def test_missing_portuguese_and_azorean_regions_never_receive_zero_percentages(self):
        p=self.panel;sources=p.models[BRAZIL_NO_RECENT];gaps=unavailable_iberian_references(sources)
        self.assertEqual(len(gaps),2)
        self.assertFalse(any('Portugal' in s['label'] for s in sources))
        self.assertTrue(all(x.startswith('Canary2018_') for x in next(s for s in sources if s['label']==IBERIAN_CANARY_LABEL)['populations']))
        self.assertEqual(unavailable_iberian_references(p.models[BRAZIL_RECENT]),[])
        r=dict(name='Example',rows=[dict(source='Main',section='Europeu',percent=100,reference_n=1,populations=[])],
            qc=dict(n_snps=3000,n_chromosomes=22),warnings=[],reference_manifest=[dict(label='Main',populations=['Basque_Spanish.HO'],n=9,population_details=[p.catalog_by_id['Basque_Spanish.HO']])],unavailable_references=gaps)
        for lang in ('pt','en','es'):
            page=render_html(r,lang)
            for x in gaps:self.assertIn(translate(x['label'],lang),page)
            self.assertTrue(all('percent' not in x for x in gaps))

    def test_public_comparison_excludes_heldout_families_and_uses_same_loci(self):
        r=json.loads((ROOT/'referencias/auditoria_competicao_sefardita.json').read_text())
        self.assertEqual(r['panel_sha256'],self.panel.manifest['panel_sha256'])
        self.assertEqual(len(r['rows']),64)
        for row in r['rows']:
            training={x for s in row['training_sources'] for x in s['populations']}
            self.assertFalse(training&set(row['excluded_populations']))
        for target in {r['held_out'] for r in r['rows']}:
            self.assertEqual(len({x['loci_sha256'] for x in r['rows'] if x['held_out']==target}),1)
            self.assertEqual(len({x['snps'] for x in r['rows'] if x['held_out']==target}),1)
