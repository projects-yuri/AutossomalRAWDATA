"""Regional identity, missing-data semantics and public held-out audit integrity."""
from copy import deepcopy
from pathlib import Path
import json,unittest
import numpy as np
from ancestralidade import (Panel,BRAZIL_NO_RECENT,BRAZIL_RECENT,SEPHARDIC_MENA_EUROPE_LABEL,
    IBERIAN_BASQUE_LABEL,IBERIAN_GALICIA_LABEL,IBERIAN_CONTINENTAL_LABEL,IBERIAN_CANARY_LABEL,
    european_sources,LATAM_IBERIAN_ADDITIONS,unavailable_iberian_references,render_html,percent,IBERIAN_PENINSULAR_LABEL,IBERIAN_ATLANTIC_LABEL,regional_iberian_sources)
from modelos import validate_config
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]

class IberianRegionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_mainland_excludes_islands_and_insular_uses_cone_sul_cohorts(self):
        p=self.panel;sources=p.models[BRAZIL_NO_RECENT];g={s['label']:s for s in sources}
        self.assertEqual(len(sources),12)
        mainland=g[IBERIAN_PENINSULAR_LABEL]['populations']
        self.assertEqual(set(mainland),{x for x in european_sources(p.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS if not x.startswith(('Spanish_Baleares','Spanish_Mallorca','Spanish_Eivissa','Spanish_Menorca'))}|{'IberiaV66_LeonExtra','Portugal_GSE129663'})
        self.assertEqual(len(mainland),len(set(mainland)))
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in mainland),200)
        self.assertNotIn(IBERIAN_ATLANTIC_LABEL,g)
        self.assertFalse(any(x.startswith('Canary2018_') for s in sources for x in s['populations']))

    def test_previous_full_and_regional_models_merge_but_custom_selections_remain(self):
        p=self.panel;current=p.models[BRAZIL_NO_RECENT]
        old=[dict(label='Península Ibérica',section='Europeu',populations=european_sources(p.catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS)]
        old += deepcopy(current[2:])
        self.assertEqual(validate_config(p,dict(sources=old))['sources'],current)
        regional=regional_iberian_sources(p.catalog)+deepcopy(current[2:])
        self.assertEqual(validate_config(p,dict(sources=regional))['sources'],current)
        custom=deepcopy(current);custom[0]['populations']=['Spanish_Andalucia.HO'];custom[0].pop('optional_populations')
        self.assertEqual(validate_config(p,dict(sources=custom))['sources'],custom)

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

    def test_unified_presets_have_no_missing_region_cards_or_fabricated_atlantic_percentages(self):
        p=self.panel
        for sources in list(p.models.values())[:6]:
            self.assertEqual(unavailable_iberian_references(sources),[])
            self.assertNotIn(IBERIAN_ATLANTIC_LABEL,{s['label'] for s in sources})
            self.assertEqual(sum(s['label']==IBERIAN_PENINSULAR_LABEL for s in sources),1)

    def test_public_comparison_excludes_heldout_families_and_uses_same_loci(self):
        r=json.loads((ROOT/'referencias/auditoria_competicao_sefardita.json').read_text())
        self.assertEqual(r['panel_sha256'],self.panel.manifest['tuscan_subset']['parent_panel_sha256'])
        self.assertEqual(len(r['rows']),64)
        for row in r['rows']:
            training={x for s in row['training_sources'] for x in s['populations']}
            self.assertFalse(training&set(row['excluded_populations']))
        for target in {r['held_out'] for r in r['rows']}:
            self.assertEqual(len({x['loci_sha256'] for x in r['rows'] if x['held_out']==target}),1)
            self.assertEqual(len({x['snps'] for x in r['rows'] if x['held_out']==target}),1)
