"""General ancestor-error rules and explicit missing-SNP resolution limits."""
from unittest.mock import patch
import unittest
from haplogrupos import (_paternal,paternal_markers,maternal,maternal_profiles,reference,BASES)

class LineageResolutionLimitTests(unittest.TestCase):
    def synthetic(self,terminal=2,negatives=1):
        d=dict(source='synthetic reference',nodes=[['ROOT',-1],['A0-T',0],['BT',1],['B',2],['B1',3]],markers=[])
        d['markers'] += [[3000000+i,'A','G',1,f'root{i}'] for i in range(negatives)]
        d['markers'] += [[4000000+i,'A','G',2,f'backbone{i}'] for i in range(20)]
        d['markers'] += [[5000000+i,'A','G',3,f'b{i}'] for i in range(3)]
        d['markers'] += [[6000000+i,'A','G',4,f'terminal{i}'] for i in range(terminal)]
        calls={r[0]:(r[1] if r[3]==1 else r[2]) for r in d['markers']}
        return d,calls

    def classify(self,d,calls):
        paternal_markers.cache_clear()
        self.addCleanup(paternal_markers.cache_clear)
        with patch('haplogrupos.reference',return_value=d):return _paternal(calls,'yfull')

    def test_one_isolated_ancestor_negative_is_bounded_but_two_are_not_ignored(self):
        d,calls=self.synthetic();r=self.classify(d,calls)
        self.assertEqual(r['haplogroup'],'B1')
        self.assertEqual(r['tolerated_isolated_ancestor_positions'],[3000000])
        d,calls=self.synthetic(negatives=2)
        self.assertIsNone(self.classify(d,calls)['haplogroup'])
        # Two isolated negatives on different ancestors also exceed the limit.
        d,calls=self.synthetic();d['nodes'].append(['A1',1]);d['nodes'][2][1]=5
        d['markers'].append([3100000,'A','G',5,'another_ancestor']);calls[3100000]='A'
        self.assertIsNone(self.classify(d,calls)['haplogroup'])

    def test_terminal_support_is_not_relaxed_and_aliases_do_not_inflate_it(self):
        d,calls=self.synthetic(terminal=1)
        d['markers'].append([6000000,'A','G',4,'same_position_alias'])
        r=self.classify(d,calls)
        self.assertEqual(r['haplogroup'],'B')
        self.assertEqual(r['partial_subclades'],[dict(haplogroup='B1',independent_support=1,status='not_resolved',supporting_positions=[6000000])])
        # A contradiction at the called branch is not an isolated ancestor exception.
        d,calls=self.synthetic();d['markers'].append([6000002,'A','G',4,'terminal_negative']);calls[6000002]='A'
        self.assertNotEqual(self.classify(d,calls).get('haplogroup'),'B1')

    def test_missing_maternal_branch_marker_is_reported_without_inventing_its_state(self):
        d=reference('mt');profiles,positions=maternal_profiles()
        node=next(i for i,n in enumerate(d['nodes']) if n[0]=='U4c1');profile=profiles[node]
        calls={p:profile.get(p,d['reference'][p-1]) for p in positions if p!=3654 and profile.get(p,d['reference'][p-1]) in BASES}
        r=maternal(calls)
        self.assertEqual(r['haplogroup'],'U4c1')
        self.assertIn('U4c1a',r['candidates']);self.assertIn(3654,r['untyped_discriminating_positions'])
        child=next(i for i,n in enumerate(d['nodes']) if n[0]=='U4c1a')
        calls[3654]=profiles[child].get(3654,d['reference'][3654-1])
        self.assertEqual(maternal(calls)['haplogroup'],'U4c1a')
