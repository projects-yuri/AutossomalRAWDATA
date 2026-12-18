"""Missing/ambiguous SNPs must not invent a lineage or change ancestry weights."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from haplogrupos import (read_lineages, estimate_haplogroups, maternal,
    paternal, paternal_markers, reference, lineage_path, haplogroup_line)


class HaplogroupTests(unittest.TestCase):
    def test_haploid_formats_and_conflicting_duplicates(self):
        text = ('rs1,MT,750,G\nrs2,26,1438,GG\nrs3,chrM,4769,G,G\n'
                'rs4,Y,10000000,A,A\nrs5,24,11000000,CT\n'
                'rs6,MT,750,A\nrs7,25,15326,GG\nrs8,Y,100,TT\n')
        calls, qc = read_lineages(text)
        self.assertEqual(calls['MT'], {1438: 'G', 4769: 'G'})
        self.assertEqual(calls['Y'], {10000000: 'A'})
        self.assertEqual(qc['MT']['conflicting_positions'], 1)
        calls, _ = read_lineages('rs1 MT 1438 A A C T\nrs2 MT 1438 AA')
        self.assertEqual(calls['MT'], {})

    def test_missing_sites_build_and_simulation(self):
        r = estimate_haplogroups('rs1 Y 10000000 --\nrs2 MT 750 --')
        self.assertIsNone(r['paternal']['haplogroup'])
        self.assertIsNone(r['maternal']['haplogroup'])
        self.assertEqual(estimate_haplogroups('', simulation=True)['maternal']['status'], 'simulation')
        self.assertEqual(estimate_haplogroups('# genome build 36\n',build='36')['paternal']['status'], 'unsupported_build')
        self.assertIn('Insufficient data', haplogroup_line({}, 'en'))

    def test_maternal_competing_h_branches_resolve_only_to_h(self):
        # The same sparse observation fits H3p* and H39: do not pick the first.
        data = reference('mt')
        positions = {pos for _, _, changes in data['nodes'] for pos, _ in changes}
        calls = {p: data['reference'][p - 1] for p in positions
                 if 1 <= p <= 16569 and p not in {6776, 16222, 146, 8245, 9007, 15885}}
        for p, a in {263:'G', 8860:'G', 750:'G', 1438:'G', 4769:'G', 15326:'G', 16299:'G'}.items():
            calls[p] = a
        result = maternal(calls)
        self.assertEqual(result['haplogroup'], 'H')
        self.assertGreater(result['candidate_count'], 1)
        self.assertIsNone(maternal({750:'G'})['haplogroup'])

    def test_paternal_requires_supported_consistent_branch(self):
        data = reference('y')
        markers = paternal_markers()
        target = next(i for i, n in enumerate(data['nodes']) if n[0] == 'R1b1a1b')
        path = set(lineage_path(data['nodes'], target))
        calls = {pos: rows[0][0] for pos, rows in markers.items()}
        for pos, rows in markers.items():
            if any(row[2] in path for row in rows):
                calls[pos] = rows[0][1]
        self.assertEqual(paternal(calls)['haplogroup'], 'R1b1a1b')
        # Two derived calls plus mostly ancestral calls on a rival branch are
        # isolated discordance, not strong evidence for a second lineage.
        other = next(i for i, n in enumerate(data['nodes']) if n[0] == 'E')
        extra = [pos for pos, rows in markers.items() if any(row[2] == other for row in rows)][:2]
        for pos in extra:
            calls[pos] = markers[pos][0][1]
        self.assertEqual(paternal(calls)['haplogroup'], 'R1b1a1b')
        # A rival supported by multiple positives without measured negatives
        # must remain inconclusive, even when the first lineage has more SNPs.
        for pos, rows in markers.items():
            if any(row[2] == other for row in rows) and pos not in extra:
                calls.pop(pos, None)
        self.assertIsNone(paternal(calls)['haplogroup'])

    def test_maternal_small_discordance_does_not_discard_supported_lineage(self):
        from haplogrupos import maternal_profiles
        data = reference('mt')
        profiles, positions = maternal_profiles()
        target = next(i for i, n in enumerate(data['nodes']) if n[0] == 'U4c1')
        calls = {p: profiles[target].get(p, data['reference'][p - 1]) for p in positions}
        # Synthetic errors from a public reference profile, not an individual.
        for p in (73, 750, 1438):
            calls[p] = next(a for a in 'ACGT' if a != calls[p])
        result = maternal(calls)
        self.assertIsNotNone(result['haplogroup'])
        self.assertEqual(result['mismatches'], 3)
        self.assertEqual(len(result['discordant_positions']), 3)
        # Widespread discordance must still be rejected.
        for p in list(sorted(positions))[:100]:
            calls[p] = next(a for a in 'ACGT' if a != calls[p])
        self.assertIsNone(maternal(calls)['haplogroup'])

    def test_approximate_y_support_is_major_only_and_recurrence_is_excluded(self):
        data = dict(source='synthetic reference',
                    nodes=[['ROOT', -1], ['BT', 0], ['B', 1], ['B2a', 2], ['R', 1]],
                    markers=[[3000000+i, 'A', 'G', 1, f'root{i}'] for i in range(20)],
                    approximate_major_markers=[[4000000+i, 'C', 'T', 2, f'broad{i}'] for i in range(3)])
        # A single stable terminal call cannot promote the major-group result.
        data['markers'] += [[5000000, 'A', 'G', 3, 'terminal'],
                            [6000000, 'A', 'G', 4, 'recurrentR']]
        data['approximate_major_markers'].append([6000000, 'A', 'G', 2, 'recurrentB'])
        calls = {r[0]: r[2] for r in data['markers'] + data['approximate_major_markers']}
        paternal_markers.cache_clear()
        self.addCleanup(paternal_markers.cache_clear)
        with patch('haplogrupos.reference', return_value=data):
            self.assertNotIn(6000000, paternal_markers())
            result = paternal(calls)
            self.assertEqual(result['haplogroup'], 'B')
            self.assertEqual(result['approximate_major_support'], 3)
            # Repeated aliases at a single site never count as three SNPs.
            for r in data['approximate_major_markers'][:3]:
                r[0] = 4000000
            paternal_markers.cache_clear()
            self.assertNotEqual(paternal(calls)['haplogroup'], 'B')
            # A provisional alias cannot erase stable placement at that site.
            data['markers'] += [[4000000, 'C', 'T', 2, 'stable1'],
                                [4000001, 'C', 'T', 2, 'stable2']]
            paternal_markers.cache_clear()
            self.assertEqual(paternal(calls)['haplogroup'], 'B')

    def test_same_header_in_html_png_and_json(self):
        from ancestralidade import render_html, save_png
        import matplotlib.axes
        from unittest.mock import patch
        result = dict(name='K <script>', rows=[], warnings=[], reference_manifest=[],
                      qc=dict(n_snps=1234, n_chromosomes=22),
                      haplogroups=dict(paternal=dict(haplogroup=None, status='insufficient_data'),
                                       maternal=dict(haplogroup='H', status='estimated')))
        for language in ['pt', 'en', 'es']:
            page = render_html(result, language)
            paternal_label='Paternal Haplogroup' if language=='en' else 'Haplogrupo paterno'
            maternal_label='Maternal Haplogroup' if language=='en' else 'Haplogrupo materno'
            from i18n import translate
            for removed in ['Ancestralidade Aberta · modelo exploratório','Composição estimada com as referências selecionadas','SNPs','HMM diploide']:
                self.assertNotIn(translate(removed,language),page)
            self.assertIn('K &lt;script&gt;', page)
            self.assertLess(page.index('</h1>'), page.index(paternal_label+':'))
            self.assertIn(maternal_label+': H', page)
            self.assertIn('<strong>'+paternal_label+':', page)
        with tempfile.TemporaryDirectory() as temp:
            with patch.object(matplotlib.axes.Axes, 'text', autospec=True) as text:
                save_png(result, Path(temp)/'report.png', 'en')
                labels = [str(call.args[3]) for call in text.call_args_list]
                self.assertTrue(any('Paternal Haplogroup:' in s and 'Maternal Haplogroup: H' in s for s in labels))
                self.assertFalse(any('exploratory' in label or 'SNPs' in label or 'Composition estimated' in label for label in labels))
                header = next(c for c in text.call_args_list if 'Paternal Haplogroup:' in str(c.args[3]))
                self.assertEqual(header.kwargs['weight'], 'bold')
        self.assertEqual(json.loads(json.dumps(result))['haplogroups']['maternal']['haplogroup'], 'H')


if __name__ == '__main__':
    unittest.main()
