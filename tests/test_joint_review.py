"""Joint sensitivity and immediate preset application; no ancestry targets."""
from pathlib import Path
from copy import deepcopy
import unittest
from ancestralidade import Panel, simulated_raw
from mediterraneo import joint_variants, compare_joint, ITALIAN, JEWISH

ROOT=Path(__file__).resolve().parents[1]


class JointReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.panel=Panel(ROOT/'referencias')

    def test_full_factorial_changes_only_declared_groups_and_preserves_input(self):
        p=self.panel;s=p.models['América Latina'];original=deepcopy(s)
        variants=joint_variants(p,s)
        self.assertEqual(len(variants),8)
        self.assertEqual(len({(v['iberian_pool'],v['italian_included'],v['jewish_pool']) for v in variants}),8)
        other=lambda src:{x['label']:x for x in src if x['label'] not in {'Ibérico',ITALIAN,JEWISH}}
        for v in variants:
            p.validate_sources(v['sources'])
            self.assertEqual(other(v['sources']),other(s))
            self.assertEqual(any(x['label']==ITALIAN for x in v['sources']),v['italian_included'])
            self.assertFalse(any('Druze.HO' in x['populations'] for x in v['sources']))
        self.assertEqual(s,original)

    def test_omitted_italian_is_a_control_and_custom_pools_are_not_overwritten(self):
        p=self.panel
        self.assertEqual(len(joint_variants(p,p.models['América Latina — sem fonte italiana'])),8)
        custom=deepcopy(p.models['América Latina']);custom[0]['populations']=['Spanish_Galicia.HO']
        original=deepcopy(custom)
        with self.assertRaises(ValueError):joint_variants(p,custom)
        self.assertEqual(custom,original)

    def test_real_hmm_uses_identical_loci_and_preserves_omission_semantics(self):
        p=self.panel;raw=b'\n'.join(simulated_raw(p).splitlines()[:3003])+b'\n'
        config=dict(sources=deepcopy(p.models['América Latina']),build='37',spacing_cm=.02,
                    generations=8,reference_min_coverage=.8)
        original=deepcopy(config);report=compare_joint(p,raw,config)
        self.assertEqual(config,original)
        self.assertEqual(len(report['rows']),8)
        self.assertEqual(len({r['qc']['analyzed_loci_sha256'] for r in report['analyses']}),1)
        self.assertEqual(len({r['snps'] for r in report['rows']}),1)
        for row,analysis in zip(report['rows'],report['analyses']):
            self.assertEqual(row['italian'] is None,not row['italian_included'])
            self.assertAlmostEqual(sum(r['percent'] for r in analysis['rows']),100,places=6)

    def test_model_selection_applies_immediately_and_clears_previous_report(self):
        from streamlit.testing.v1 import AppTest
        at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=30).run()
        at.session_state.result={'obsolete':True};at.session_state.downloads={'obsolete':True}
        at.selectbox(key='preset').select('América Latina — sem fonte italiana').run()
        self.assertFalse(at.exception)
        self.assertIsNone(at.session_state.result)
        self.assertIsNone(at.session_state.downloads)
        self.assertFalse(any(s['label']==ITALIAN for s in at.session_state.sources))
        at.selectbox(key='preset').select('América Latina').run()
        self.assertTrue(any(s['label']==ITALIAN for s in at.session_state.sources))
