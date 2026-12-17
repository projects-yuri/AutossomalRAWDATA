"""Names migrate without changing reference alleles; Atlantic scope stays explicit."""
from pathlib import Path
from copy import deepcopy
import html,unittest
import numpy as np
from ancestralidade import (Panel,BRAZIL_NO_RECENT,IBERIAN_REGIONAL_ALIASES,IBERIAN_CANARY_LABEL,
    IBERIAN_ATLANTIC_PARTIAL_NOTE,IBERIAN_NORTH_PORTUGAL_LABEL,IBERIAN_SOUTH_PORTUGAL_LABEL,
    IBERIAN_AZORES_LABEL,reference_description,unavailable_iberian_references,render_html)
from modelos import validate_config,refresh_latam_sources
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]

class IberianNamingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_v115_names_migrate_without_changing_counts_frequencies_or_coverage(self):
        p=self.panel;current=p.models[BRAZIL_NO_RECENT];old=deepcopy(current)
        inverse={new:previous for previous,new in IBERIAN_REGIONAL_ALIASES.items()}
        for s in old:s['label']=inverse.get(s['label'],s['label'])
        original=deepcopy(old)
        self.assertEqual(refresh_latam_sources(p,old),current)
        self.assertEqual(validate_config(p,dict(sources=old))['sources'],current)
        self.assertEqual(old,original)
        old_f,old_c,old_m=p.frequencies(old);new_f,new_c,new_m=p.frequencies(current)
        np.testing.assert_array_equal(old_f,new_f);np.testing.assert_array_equal(old_c,new_c)
        self.assertEqual([x['n'] for x in old_m],[x['n'] for x in new_m])

    def test_requested_atlantic_name_discloses_canary_only_support_before_population_names(self):
        p=self.panel;src=next(s for s in p.models[BRAZIL_NO_RECENT] if s['label']==IBERIAN_CANARY_LABEL)
        self.assertEqual(src['label'],'Ibérico Atlântico — Açores & Canárias')
        self.assertTrue(all(x.startswith('Canary2018_') for x in src['populations']))
        manifest=p.frequencies([src,dict(label='Other',populations=['Yoruba.HO'],section='Subsaariano')])[2]
        row=dict(source=src['label'],section='Europeu',percent=100,reference_n=416,populations=src['populations'])
        gaps=unavailable_iberian_references(p.models[BRAZIL_NO_RECENT])
        self.assertEqual({x['label'] for x in gaps},{IBERIAN_NORTH_PORTUGAL_LABEL,IBERIAN_SOUTH_PORTUGAL_LABEL,IBERIAN_AZORES_LABEL})
        self.assertEqual(next(x for x in gaps if x['label']==IBERIAN_AZORES_LABEL)['component_of'],src['label'])
        r=dict(name='Example',rows=[row],warnings=[],qc=dict(n_snps=3000,n_chromosomes=22),reference_manifest=manifest,unavailable_references=gaps)
        for lang in ['pt','en','es']:
            desc=reference_description(row,r,lang)
            self.assertTrue(desc.startswith('416 referências · '+translate(IBERIAN_ATLANTIC_PARTIAL_NOTE,lang)))
            page=html.unescape(render_html(r,lang))
            self.assertIn(translate(IBERIAN_ATLANTIC_PARTIAL_NOTE,lang),page)
            self.assertIn(translate(src['label'],lang),page)
            self.assertTrue(all('percent' not in x for x in gaps))
