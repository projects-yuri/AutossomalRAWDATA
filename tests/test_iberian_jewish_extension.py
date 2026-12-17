"""Reference provenance, alias deduplication and intentional model omission."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest
import pandas as pd
from ancestralidade import Panel, analyze, simulated_raw, render_html
from modelos import validate_config, config_bytes, refresh_latam_sources
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from extend_european_references import unique_groups

class ExtensionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel=Panel(Path(__file__).resolve().parents[1]/'referencias')

    def test_alias_deduplication_excludes_previously_imported_people(self):
        fam=pd.DataFrame([['Old.DG','a.DG'],['New.HO','a.HO'],['New.HO','b.HO']])
        groups=unique_groups(fam,{'Old.DG'},[('Alias','New.HO','new')])
        self.assertEqual(groups[0][3],[2])
        self.assertEqual(groups[0][4]['excluded_duplicate_n'],1)

    def test_expanded_groups_and_provenance_totals(self):
        p=self.panel;groups={s['label']:s for s in p.models['Brasil - Amostra com Imigrantes Recentes']}
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Ibéricos Peninsulares — Portugal & Espanha']['populations']),20)
        self.assertEqual(sum(p.catalog_by_id[x]['n'] for x in groups['Judeu Sefardita — MENA & Europa']['populations']),14)
        ledger=p.manifest['iberian_jewish_extension']
        self.assertEqual(ledger['individuals_added'],25)
        self.assertEqual(sum(g['n'] for g in ledger['groups']),25)
        for g in ledger['groups']:
            self.assertEqual(g['original_family_n']-g['excluded_duplicate_n'],g['n'])
        self.assertNotIn('Iraqi_Jew.HO',{x for g in groups.values() for x in g['populations']})

