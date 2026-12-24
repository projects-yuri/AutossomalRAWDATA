import io, gzip, json, tempfile, unittest, zipfile
from pathlib import Path
import numpy as np
from ancestralidade import demonstration_sources,Panel,read_raw,harmonize,hmm_forward,hmm_posterior,emissions,analyze,simulated_raw,export_result

ROOT=Path(__file__).resolve().parents[1]

class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel=Panel(ROOT/'referencias')

    def test_raw_formats_and_compressed(self):
        examples=[
            b'# genome build 37\nrsid\tchromosome\tposition\tallele1\tallele2\nrs1\t1\t100\tA\tG\n',
            b'# 23andMe\n# rsid chromosome position genotype\nrs1\t1\t100\tAG\n',
            b'"RSID","CHROMOSOME","POSITION","RESULT"\n"rs1","1","100","AG"\n',
            b'rs1 1 100 AG\n',
        ]
        for data in examples:
            self.assertEqual(read_raw(data)[0],{('rs1',1,100):'AG'})
        self.assertEqual(read_raw(gzip.compress(examples[0]))[0],read_raw(examples[0])[0])
        b=io.BytesIO()
        with zipfile.ZipFile(b,'w') as z:z.writestr('folder/raw.csv',examples[2])
        self.assertEqual(read_raw(b.getvalue())[0],read_raw(examples[0])[0])
        with self.assertRaisesRegex(ValueError,'38'):
            read_raw(b'# genome build 38\nrs1 1 100 AG\n')

    def test_duplicate_conflicts_and_unified(self):
        data=b'rs1 1 100 A G A G\nrs2 1 101 C C T T\nrs3 1 102 A G\nrs3 1 102 A A\nrs4 1 104 A A\n'
        lookup,qc=read_raw(data)
        self.assertNotIn(('rs2',1,101),lookup)
        self.assertNotIn(('rs3',1,102),lookup)
        self.assertEqual(qc['conflicting_loci'],2)
        self.assertEqual(lookup[('rs1',1,100)],'AG')

    def test_dense_hmm_equivalence_with_reset(self):
        rng=np.random.default_rng(3);n,k=8,3
        P=rng.uniform(.02,.98,size=(n,k));g=rng.integers(0,3,size=n)
        E=emissions(P,g);s=np.array([0,.9,.4,.7,0,.99,.6,.3]);w=np.array([.2,.3,.5])
        transitions=[np.kron(x*np.eye(k)+(1-x)*np.tile(w,(k,1)),x*np.eye(k)+(1-x)*np.tile(w,(k,1))) for x in s]
        a=np.outer(w,w).ravel();hist=[];scales=[];ll=0
        for t in range(n):
            if t:a=a@transitions[t]
            a=a*E[t].ravel();z=a.sum();ll+=np.log(z);a/=z;hist.append(a.copy());scales.append(z)
        back=np.ones(k*k);post=[]
        for t in reversed(range(n)):
            q=hist[t]*back;q/=q.sum();post.append(q.reshape(k,k).sum(1))
            if t:back=transitions[t]@(E[t].ravel()*back)/scales[t]
        self.assertAlmostEqual(hmm_forward(E,s,w),ll,places=11)
        np.testing.assert_allclose(hmm_posterior(E,s,w),np.array(post[::-1]),atol=1e-11)

    def test_model_validation(self):
        p=self.panel
        for model in p.models.values():p.validate_sources(model)
        model=json.loads(json.dumps(next(iter(p.models.values()))))
        model[1]['populations'].append(model[0]['populations'][0])
        with self.assertRaisesRegex(ValueError,'duas fontes'):p.validate_sources(model)
        self.assertEqual(p.manifest['n_snps'],len(p.z['pos']))
        self.assertTrue((p.z['ac']<=2*p.z['called']).all())

    def test_complement_orientation(self):
        p=self.panel;comp=str.maketrans('ACGT','TGCA')
        lines=[]
        for rs,ch,pos,a1,a2 in zip(p.z['rsid'][:500],p.z['chr'][:500],p.z['pos'][:500],p.z['a1'][:500],p.z['a2'][:500]):
            lines.append(f'{rs} {ch} {pos} {a1.translate(comp)}{a1.translate(comp)}')
        ids,g,qc=harmonize(p,'\n'.join(lines).encode())
        self.assertEqual(qc['complement'],len(ids))
        self.assertTrue((g==2).all())

    def test_end_to_end_under_model_assumptions(self):
        p=self.panel
        r=analyze(p,simulated_raw(p),demonstration_sources(p.catalog),name='Teste sintético <script>')
        actual=np.array([row['percent'] for row in r['rows']])
        self.assertAlmostEqual(actual.sum(),100,places=8)
        self.assertTrue(np.max(np.abs(actual-[55,35,10]))<12,actual)
        self.assertTrue(r['optimizer']['converged'])
        self.assertEqual(set(r['haplogroups']), {'paternal', 'maternal'})
        self.assertTrue(all(row['haplogroup'] is None for row in r['haplogroups'].values()))
        with tempfile.TemporaryDirectory() as tmp:
            archive=export_result(r,Path(tmp)/'result')
            with zipfile.ZipFile(archive) as z:
                self.assertEqual(set(z.namelist()),{'relatorio.html','resultado.json','modelo.json','percentuais.csv','cromossomos.csv','ancestralidade.png','balanceamento.csv'})
                self.assertIn(b'&lt;script&gt;',z.read('relatorio.html'))
                self.assertNotIn(b'<script>',z.read('relatorio.html'))
        print('Synthetic end-to-end:',actual.round(3).tolist(),'SNPs:',r['qc']['n_snps'])

if __name__=='__main__':unittest.main(verbosity=2)
