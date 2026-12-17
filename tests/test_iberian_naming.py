"""Unified labels preserve observed frequencies; old splits migrate atomically."""
from pathlib import Path
from copy import deepcopy
import html,unittest
import numpy as np
from ancestralidade import (Panel,BRAZIL_NO_RECENT,IBERIAN_PENINSULAR_LABEL,IBERIAN_ATLANTIC_LABEL,
    regional_iberian_sources,unavailable_iberian_references,render_html)
from modelos import validate_config,refresh_latam_sources
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]

class IberianNamingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_old_unified_label_migrates_without_changing_alleles_and_split_default_merges(self):
        p=self.panel;current=p.models[BRAZIL_NO_RECENT];old=deepcopy(current)
        old[0]['label']='Península Ibérica'
        self.assertEqual(refresh_latam_sources(p,old),current)
        self.assertEqual(validate_config(p,dict(sources=old))['sources'],current)
        old_f,old_c,old_m=p.frequencies(old);new_f,new_c,new_m=p.frequencies(current)
        np.testing.assert_array_equal(old_f,new_f);np.testing.assert_array_equal(old_c,new_c)
        self.assertEqual([x['n'] for x in old_m],[x['n'] for x in new_m])
        split=regional_iberian_sources(p.catalog)+deepcopy(current[1:])
        before=deepcopy(split)
        self.assertEqual(refresh_latam_sources(p,split),current)
        self.assertEqual(split,before)
        self.assertGreater(int((new_c>=.8).all(1).sum()),int((p.frequencies(split)[1]>=.8).all(1).sum()))

    def test_requested_names_localize_and_missing_region_notices_are_absent(self):
        p=self.panel;src=p.models[BRAZIL_NO_RECENT][0]
        self.assertEqual(src['label'],'Ibéricos Peninsulares — Portugal & Espanha')
        self.assertEqual(IBERIAN_ATLANTIC_LABEL,'Ibéricos Atlânticos — Açores & Madeira')
        manifest=p.frequencies(p.models[BRAZIL_NO_RECENT])[2]
        row=dict(source=src['label'],section='Europeu',percent=100,reference_n=220,populations=src['populations'])
        r=dict(name='Example',rows=[row],warnings=[],qc=dict(n_snps=15000,n_chromosomes=22),reference_manifest=manifest,unavailable_references=[])
        for lang in ['pt','en','es']:
            page=html.unescape(render_html(r,lang))
            self.assertIn(translate(src['label'],lang),page)
            self.assertNotIn('aa-notice">',page)
            self.assertNotIn(translate(IBERIAN_ATLANTIC_LABEL,lang),page)
        self.assertEqual(unavailable_iberian_references(p.models[BRAZIL_NO_RECENT]),[])
