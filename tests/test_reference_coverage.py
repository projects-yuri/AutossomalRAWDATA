"""A supplemental chip must not erase the core reference's measured loci."""
from copy import deepcopy
from pathlib import Path
import unittest
import numpy as np

from ancestralidade import Panel
from modelos import validate_config, refresh_latam_sources, configure_population

ROOT=Path(__file__).resolve().parents[1]


class ReferenceCoverageTests(unittest.TestCase):
    def small_panel(self):
        panel=Panel.__new__(Panel)
        panel.catalog=[dict(id='core',label='Core',region='Europeu',n=2),
                       dict(id='supplement',label='Supplement',region='Europeu',n=10),
                       dict(id='other',label='Other',region='Subsaariano',n=4)]
        panel.catalog_by_id={p['id']:p for p in panel.catalog}
        panel.index={p['id']:i for i,p in enumerate(panel.catalog)}
        panel.z=dict(ac=np.array([[4,0,4],[2,20,4],[1,1,4]]),
                     called=np.array([[2,0,4],[2,10,4],[2,2,4]]))
        sources=[dict(label='Europe',section='Europeu',populations=['core','supplement'],
                      optional_populations=['supplement']),
                 dict(label='Africa',section='Subsaariano',populations=['other'])]
        return panel,sources

    def test_missing_and_low_coverage_supplement_never_fill_reference_alleles(self):
        panel,sources=self.small_panel()
        frequencies,coverage,manifest=panel.frequencies(sources)
        np.testing.assert_allclose(frequencies[:,0],[4.5/5,22.5/25,1.5/5])
        np.testing.assert_allclose(coverage[:,0],[1,1,1])
        self.assertEqual(manifest[0]['coverage_populations'],['core'])
        self.assertEqual(manifest[0]['n'],12)  # selected, not falsely all measured
        metric=panel.reference_metrics(sources,np.arange(3))[0]
        self.assertEqual((metric['called_individuals_min'],metric['called_individuals_max']),(2,12))
        self.assertEqual(metric['populations'][1]['covered_snps'],1)
        # A stricter user coverage threshold also applies to the supplement.
        panel.z['called'][1,1]=8
        panel.z['ac'][1,1]=16
        stricter=panel.frequencies(sources,coverage=.9)[0]
        self.assertAlmostEqual(stricter[1,0],2.5/5)

    def test_required_pool_keeps_original_observed_individual_mean_and_filter(self):
        panel,sources=self.small_panel()
        sources[0].pop('optional_populations')
        p,c,_=panel.frequencies(sources)
        np.testing.assert_allclose(p[:,0],[4.5/5,22.5/25,2.5/9])
        np.testing.assert_allclose(c[:,0],[2/12,1,4/12])
        np.testing.assert_allclose(p[:,1],.5)

    def test_supplement_requires_a_selected_required_population(self):
        panel,sources=self.small_panel()
        for bad in (['core','supplement'],['unknown'],['supplement','supplement'],'supplement',[{}]):
            changed=deepcopy(sources);changed[0]['optional_populations']=bad
            with self.assertRaises(ValueError):panel.validate_sources(changed)

    def test_model_round_trip_migration_and_custom_edit_preserve_policy(self):
        panel=Panel(ROOT/'referencias');sources=panel.models['Brasil - Amostra com Imigrantes Recentes']
        german=next(i for i,s in enumerate(sources) if s['label']=='Alemanha & Europa Central')
        self.assertEqual(validate_config(panel,dict(sources=sources))['sources'],sources)
        previous=deepcopy(sources);previous[german].pop('optional_populations')
        self.assertEqual(refresh_latam_sources(panel,previous),sources)
        changed=configure_population(panel,sources,'Japanese.HO',target=german)
        self.assertNotIn('optional_populations',changed[german])
        changed=configure_population(panel,sources,'Czech.HO',action='add')
        panel.validate_sources(changed)
        self.assertFalse(any(s.get('optional_populations') for s in changed if s['label']=='Alemanha & Europa Central'))
        self.assertEqual(next(s for s in changed if s['label']=='Judeu Sefardita — MENA & Europa')['optional_populations'],['Sephardic_Bulgaria_GSE21478'])

    def test_partial_german_coverage_keeps_czech_loci_and_other_sources_strict(self):
        panel=Panel(ROOT/'referencias');sources=panel.models['Brasil - Amostra com Imigrantes Recentes']
        german=next(i for i,s in enumerate(sources) if s['label']=='Alemanha & Europa Central')
        p,c,_=panel.frequencies(sources)
        old=deepcopy(sources);old[german].pop('optional_populations')
        old_p,old_c,_=panel.frequencies(old)
        idx=panel.index['Czech.HO']
        np.testing.assert_allclose(c[:,german],panel.z['called'][:,idx]/panel.catalog_by_id['Czech.HO']['n'])
        self.assertGreater((c[:,german]>=.8).sum(),(old_c[:,german]>=.8).sum())
        for j in range(len(sources)):
            if j!=german:
                np.testing.assert_array_equal(p[:,j],old_p[:,j])
                np.testing.assert_array_equal(c[:,j],old_c[:,j])


if __name__=='__main__':unittest.main()
