import json, tempfile, unittest
from copy import deepcopy
from pathlib import Path
import numpy as np
from PIL import Image
from ancestralidade import (Panel, VERSION, analyze, simulated_raw, emissions,
    hmm_posterior_context, hmm_posterior, render_html, save_png, export_result)
from similaridade import score_candidates, relative_tiers, compute_similarity
from interface import DARK_REPORT, SIMILARITY_COLORS
from modelos import validate_config

ROOT=Path(__file__).resolve().parents[1]

class SimilarityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=Panel(ROOT/'referencias')

    def test_predictive_context_excludes_focal_emission_and_posterior_unchanged(self):
        P=np.array([[.2,.8],[.4,.7],[.7,.3],[.3,.9]])
        g=np.array([2,1,0,2]);w=np.array([.4,.6]);r=np.array([0.,.7,.2,.8])
        E=emissions(P,g)
        q,ctx=hmm_posterior_context(E,r,w)
        np.testing.assert_allclose(q,hmm_posterior(E,r,w),atol=1e-12)
        np.testing.assert_allclose(ctx.sum((1,2)),1)
        for i in range(len(g)):
            empty=E.copy();empty[i]=1
            _,without=hmm_posterior_context(empty,r,w)
            np.testing.assert_allclose(ctx[i],without[i],atol=1e-12)
            post=ctx[i]*E[i];post/=post.sum()
            np.testing.assert_allclose(post.sum(1),q[i],atol=1e-12)

    def test_scores_and_colors_use_relative_data_not_fixed_labels(self):
        n=300;P=np.full((n,2),.5);g=np.full(n,2);ctx=np.zeros((n,2,2));ctx[:,0,0]=1
        freqs=[np.full(n,f) for f in [.1,.9,.5]]
        scores,keep,mass=score_candidates(P,g,ctx,0,freqs,np.ones(n,dtype=bool))
        self.assertEqual(mass,n);self.assertEqual(keep.sum(),n)
        self.assertEqual(relative_tiers(scores),['low','high','mid'])
        self.assertEqual(relative_tiers([0.,0.,0.]),['neutral']*3)
        self.assertEqual(relative_tiers([1.,.5]),['high','low'])
        self.assertEqual(relative_tiers([1.,1.,.5]),['high','high','low'])
        scores2,_,_=score_candidates(P,np.zeros(n),ctx,0,freqs,np.ones(n,dtype=bool))
        self.assertEqual(relative_tiers(scores2),['high','low','mid'])
        empty,_,_=score_candidates(P,g,ctx,0,freqs,np.arange(n)<199)
        self.assertFalse(empty)

    def test_similarity_is_a_vertical_indented_list_in_html_and_png(self):
        from unittest.mock import patch
        from matplotlib.axes import Axes
        candidates=[dict(label=label,tier=tier) for label,tier in
                    [('Umbundu','high'),('Nyaneka','mid'),('Ganguela','low')]]
        result=dict(name='Exemplo', warnings=[], rows=[
            dict(source='Bantos Ocidentais',section='Subsaariano',percent=100)],
            similarity={'sources':{'Bantos Ocidentais':{'status':'ranked','candidates':candidates}}})
        for embedded in (False,True):
            page=render_html(result,show_references=False,embedded=embedded)
            expected='<ul class="aa-sim-list">'+''.join(
                f'<li class="aa-sim-{c["tier"]}">{c["label"]}</li>' for c in candidates)+'</ul>'
            self.assertIn(expected,page)
            self.assertIn('list-style:disc outside',page)
            self.assertIn('display:list-item',page)
            self.assertIn('.aa-similarity{font-size:19px',page)
            self.assertIn('.aa-row strong{font-size:25px',page)
            self.assertNotIn('aa-sim-legend',page)
            self.assertNotIn('Azul: maior',page)
            self.assertNotIn('Semelhança relativa às referências comparadas',page)
        with tempfile.TemporaryDirectory() as folder:
            with patch.object(Axes,'text',autospec=True) as draw:
                save_png(result,Path(folder)/'report.png',show_references=False)
            positions={call.args[3]:call.args[1:3] for call in draw.call_args_list
                       if call.args[3] in ['Bantos Ocidentais','✦ Índice de semelhança:']+[c['label'] for c in candidates]}
            parent=positions['Bantos Ocidentais']
            heading=positions['✦ Índice de semelhança:']
            children=[positions[c['label']] for c in candidates]
            self.assertGreater(heading[0],parent[0]);self.assertGreater(heading[1],parent[1])
            self.assertTrue(all(x>heading[0] for x,y in children))
            self.assertTrue(heading[1]<children[0][1]<children[1][1]<children[2][1])
            self.assertEqual(len({x for x,y in children}),1)
            text_sizes={call.args[3]:call.kwargs.get('fontsize') for call in draw.call_args_list}
            self.assertEqual(text_sizes['Bantos Ocidentais'],16)
            self.assertEqual(text_sizes['✦ Índice de semelhança:'],14)
            self.assertTrue(all(text_sizes[c['label']]==14 for c in candidates))
            self.assertNotIn('Azul: maior',' '.join(text_sizes))
            self.assertNotIn('Semelhança relativa às referências comparadas',' '.join(text_sizes))
        # No model migration for this presentation-only release.
        original=deepcopy(next(iter(self.p.models.values())))
        self.assertEqual(validate_config(self.p,dict(version='1.33.1',sources=original))['sources'],original)

    def test_real_panel_candidates_and_dark_exports(self):
        p=self.p;s=list(p.models.values())[1];original=deepcopy(s)
        r=analyze(p,simulated_raw(p),s,name='Nome do relatório',marker_ids=np.arange(0,len(p.z['rsid']),3))
        self.assertEqual(s,original);self.assertEqual(r['config']['sources'],original)
        self.assertAlmostEqual(sum(x['percent'] for x in r['rows']),100,places=7)
        groups=r['similarity']['sources']
        self.assertEqual(groups['Península Ibérica']['status'],'ranked')
        regions={c['label'] for c in groups['Península Ibérica']['candidates']}
        self.assertTrue({'Andaluzia','Galícia','Aragão','País Basco'}<=regions)
        self.assertEqual({c['label'] for c in groups['Insular Ibérico']['candidates']},{'Canárias','Baleares','Menorca'})
        italy=groups['Península Itálica & Mediterrâneo']['candidates']
        self.assertEqual({c['label'] for c in italy},{'Norte da Itália','Sicília','Calábria','Campânia'})
        guinea=groups['Golfo da Guiné']
        self.assertEqual({c['label'] for c in guinea['candidates']},{'Yoruba','Esan','Igbo','Mende'})
        self.assertEqual(guinea['status'],'ranked')
        self.assertEqual({c['tier'] for c in guinea['candidates']},{'high','mid','low'})
        self.assertEqual(groups['Caçadores-coletores da África Central']['candidates'][0]['tier'],'neutral')
        self.assertEqual(len(groups['Indígenas Americanos']['unranked_frequency_supplements']),6)
        for lang,title in [('pt','Índice de semelhança'),('en','Similarity index'),('es','Índice de similitud')]:
            page=render_html(r,lang,show_references=False)
            live=render_html(r,lang,embedded=True)
            self.assertIn('Nome do relatório <span class="aa-brand-wrap">—',page)
            self.assertIn('✦ '+title,page)
            self.assertIn('aa-sim-high',page)
            self.assertIn('aa-sim-low',page)
            self.assertIn(DARK_REPORT['background'],page)
            self.assertNotIn('html,body',live)
            self.assertNotIn('<small>',page)
            with tempfile.TemporaryDirectory() as folder:
                output=Path(folder)/'report.png'
                save_png(r,output,language=lang,show_references=False)
                with Image.open(output) as im:
                    self.assertEqual(im.getpixel((1,1))[:3],(23,23,31))
                    self.assertEqual(im.size[0],1800)
        json.dumps(r,allow_nan=False)
        self.assertEqual(validate_config(p,dict(version='1.32.0',sources=original))['sources'],original)

if __name__=='__main__':unittest.main()
