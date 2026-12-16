from copy import deepcopy
from pathlib import Path
import hashlib
import unittest
from ancestralidade import Panel, simulated_raw, report_sections
from diagnosticos import compare_bantu, bantu_variants, KENYA, MOZAMBIQUE

ROOT = Path(__file__).resolve().parents[1]


class DiagnosticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = Panel(ROOT / 'referencias')

    def test_reference_variants_change_only_the_eastern_pool(self):
        sources = self.panel.models['Brasil - Amostra com Imigrantes Recentes']
        original = deepcopy(sources)
        variants = bantu_variants(sources)
        self.assertEqual(len(variants), 3)
        expected = [set(KENYA + MOZAMBIQUE), set(KENYA), set(MOZAMBIQUE)]
        for (_, changed), populations in zip(variants, expected):
            self.panel.validate_sources(changed)
            for before, after in zip(original, changed):
                if before['label'] == 'Bantos Orientais':
                    self.assertEqual(set(after['populations']), populations)
                else:
                    self.assertEqual(before, after)
        self.assertEqual(sources, original)
        custom = deepcopy(sources)
        next(s for s in custom if s['label'] == 'Bantos Orientais')['populations'] = ['LWK.HO']
        with self.assertRaises(ValueError):
            bantu_variants(custom)

    def test_real_hmm_comparisons_use_identical_loci_and_preserve_config(self):
        # A short simulated RAW makes three complete fits inexpensive. This
        # checks comparison mechanics, not external ancestry accuracy.
        raw = b'\n'.join(simulated_raw(self.panel).splitlines()[:3003]) + b'\n'
        config = dict(sources=deepcopy(self.panel.models['Brasil - Amostra com Imigrantes Recentes']), build='37',
            spacing_cm=.02, generations=8, reference_min_coverage=.8)
        original = deepcopy(config)
        result = compare_bantu(self.panel, raw, config)
        self.assertEqual(config, original)
        self.assertEqual(result['raw_sha256'], hashlib.sha256(raw).hexdigest())
        self.assertEqual(len(result['rows']), 3)
        self.assertEqual(len({r['qc']['analyzed_loci_sha256'] for r in result['analyses']}), 1)
        self.assertEqual(len({r['snps'] for r in result['rows']}), 1)
        for row in result['rows']:
            self.assertGreaterEqual(row['snps'], 200)
            self.assertAlmostEqual(row['bantu_total'], row['western_bantu'] + row['eastern_bantu'])
            self.assertLessEqual(row['bantu_total'], row['ssa_total'] + 1e-6)

    def test_largest_section_comes_first_without_changing_values(self):
        result = {'rows': [dict(source='Iberian', section='Europeu', percent=39.06),
            dict(source='Bantu', section='Subsaariano', percent=47.59),
            dict(source='Native', section='Indígena americano', percent=7.24),
            dict(source='MENA', section='Ásia Ocidental e Norte da África', percent=6.11)]}
        original = deepcopy(result)
        self.assertEqual([s[0] for s in report_sections(result)],
            ['Subsaariano', 'Europeu', 'Indígena americano', 'Ásia Ocidental e Norte da África'])
        self.assertEqual(result, original)


if __name__ == '__main__':
    unittest.main(verbosity=2)
