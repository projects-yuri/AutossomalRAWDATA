"""Public reference profiles and synthetic conflicts; no individual RAW targets."""
from pathlib import Path
from unittest.mock import patch
import gzip,hashlib,json,sys,unittest
from haplogrupos import (reference,paternal_markers,_paternal,paternal_expanded,
    maternal,maternal_profiles,maternal_tree,lineage_path,BASES,estimate_haplogroups)
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from extend_yfull_references import build

class HaplogroupScopeTests(unittest.TestCase):
    def test_new_reference_is_pinned_connected_and_adds_independent_positions(self):
        d=reference('yfull');self.assertEqual(len(d['nodes']),42041)
        self.assertEqual(len(d['markers']),243553)
        self.assertTrue(all(n[1]<i for i,n in enumerate(d['nodes']) if n[1]>=0))
        self.assertEqual(sum(n[1]<0 for n in d['nodes']),1)
        self.assertTrue(all(2649520<r[0]<59034050 and r[1] in BASES and r[2] in BASES and r[1]!=r[2] for r in d['markers']))
        self.assertGreater(len(paternal_markers('yfull')),len(paternal_markers()))
        for name,digest in json.loads((ROOT/'referencias/haplogrupos/manifesto.json').read_text())['sha256'].items():
            self.assertEqual(hashlib.sha256((ROOT/'referencias/haplogrupos'/name).read_bytes()).hexdigest(),digest)
        with self.assertRaises(ValueError):build(b'{}',b'')

    def test_public_yfull_profiles_resolve_on_multiple_worldwide_branches(self):
        d=reference('yfull');markers=paternal_markers('yfull')
        for name in ['B-M8633','E-M2','Q-L275','R-M269']:
            with self.subTest(name=name):
                target=next(i for i,n in enumerate(d['nodes']) if n[0]==name)
                path=set(lineage_path(d['nodes'],target))
                calls={pos:rows[0][1] if any(r[2] in path for r in rows) else rows[0][0] for pos,rows in markers.items()}
                r=_paternal(calls,'yfull')
                self.assertEqual(r['haplogroup'],name)
                self.assertGreaterEqual(len(r['supporting_positions']),2)
                self.assertEqual(r['tree'],'YFull v14')
                self.assertEqual(len(r['supporting_positions']),len(set(r['supporting_positions'])))

    def test_reference_nomenclatures_are_not_merged_by_major_letter(self):
        old=dict(haplogroup='R1a',status='estimated',informative_positions=20)
        new=dict(haplogroup='R-M269',status='estimated',informative_positions=30)
        with patch('haplogrupos._paternal',side_effect=[old,new]),patch('haplogrupos._cross_tree_conflicts',side_effect=[{3000000,3000001},set()]):
            r=paternal_expanded({})
            self.assertIsNone(r['haplogroup']);self.assertEqual(r['reason'],'discordant_reference_trees')
            self.assertEqual(len(r['analyses']),2)
        with patch('haplogrupos._paternal',side_effect=[old,ValueError('bad checksum')]):
            r=paternal_expanded({})
            self.assertEqual(r['haplogroup'],'R1a')
            self.assertEqual(r['analyses']['YFull v14']['status'],'unavailable')

    def test_sparse_mitochondrial_data_resolves_only_a_broad_group(self):
        d=reference('mt');profiles,positions=maternal_profiles()
        node=next(i for i,n in enumerate(d['nodes']) if n[0]=='A2');profile=profiles[node]
        selected=list(profile)+[p for p in sorted(positions) if p not in profile][:45-len(profile)]
        calls={p:profile.get(p,d['reference'][p-1]) for p in selected if profile.get(p,d['reference'][p-1]) in BASES}
        self.assertTrue(20<=len(calls)<50)
        r=maternal(calls);self.assertEqual(r['haplogroup'],'A');self.assertEqual(r['resolution_scope'],'broad_only')
        self.assertGreaterEqual(len(r['supporting_markers']),3)
        self.assertIsNone(maternal(dict(list(calls.items())[:19]))['haplogroup'])

    def test_rcrs_is_not_used_as_the_ancestral_root_or_inferred_missing_calls(self):
        d=reference('mt');tree=maternal_tree();profiles,positions=maternal_profiles()
        self.assertEqual([tree[i][0] for i,n in enumerate(tree) if n[1]<0],['mt-MRCA'])
        # Actual observed rCRS-state alleles can be phylogenetically derived;
        # an all-missing file must never be filled in with these alleles.
        calls={p:d['reference'][p-1] for p in positions}
        r=maternal(calls);self.assertEqual(r['haplogroup'],'H2a2a1')
        self.assertGreaterEqual(len(r['supporting_markers']),2)
        self.assertEqual(r['ancestry_root'],'mt-MRCA')
        self.assertIsNone(estimate_haplogroups('rs1 MT 750 --')['maternal']['haplogroup'])
        # Sparse common non-H observations must not be labelled HV merely
        # because paths in the input XML start at the rCRS/H2a2a1 node.
        target=next(i for i,n in enumerate(d['nodes']) if n[0]=='A2');profile=profiles[target]
        selected=list(profile)[:8]+[p for p in sorted(positions) if p not in profile][:25]
        calls={p:profile.get(p,d['reference'][p-1]) for p in selected if profile.get(p,d['reference'][p-1]) in BASES}
        self.assertNotEqual(maternal(calls).get('haplogroup'),'HV')

    def test_masked_public_maternal_profiles_never_resolve_a_biologically_incompatible_branch(self):
        import numpy as np
        d=reference('mt');profiles,positions=maternal_profiles();tree=maternal_tree();positions=sorted(positions)
        rng=np.random.default_rng(681)
        for name in ['H2a2a1','A2','B2','C1','D1','L2a1','U4c1']:
            node=next(i for i,n in enumerate(d['nodes']) if n[0]==name);allowed=set(lineage_path(tree,node))
            for count in [35,100,500]:
                selected=rng.choice(positions,size=count,replace=False)
                calls={int(p):profiles[node].get(p,d['reference'][p-1]) for p in selected if profiles[node].get(p,d['reference'][p-1]) in BASES}
                r=maternal(calls)
                if r.get('haplogroup'):
                    resolved=next(i for i,n in enumerate(d['nodes']) if n[0]==r['haplogroup'])
                    self.assertIn(resolved,allowed)

    def test_expanded_estimator_reads_y_raw_and_exposes_both_reference_analyses(self):
        d=reference('yfull');markers=paternal_markers('yfull');node=next(i for i,n in enumerate(d['nodes']) if n[0]=='R-M269')
        path=set(lineage_path(d['nodes'],node))
        calls={pos:rows[0][1] if any(r[2] in path for r in rows) else rows[0][0] for pos,rows in markers.items()}
        text='\n'.join(f'rs{i}\tY\t{p}\t{a}{a}' for i,(p,a) in enumerate(calls.items()))
        r=estimate_haplogroups(text)
        self.assertEqual(r['paternal']['haplogroup'],'R-M269')
        self.assertEqual(set(r['paternal']['analyses']),{'ISOGG','YFull v14'})
        self.assertEqual(r['paternal']['qc']['called_positions'],len(calls))
        self.assertIsNone(r['maternal']['haplogroup'])
