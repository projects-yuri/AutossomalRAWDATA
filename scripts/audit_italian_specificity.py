"""Reference-only held-out population-mean comparison of Italian templates.

No personal RAW is read. Every held-out family's aliases are removed from all
training pools. Conditional likelihood weights are not HMM accuracy estimates,
genealogical probabilities or individual false-positive rates.
"""
from copy import deepcopy
from pathlib import Path
import sys,json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ancestralidade import Panel

NORTH=['Italian_North.HO','Italian_North_Additional.DG']
REGIONAL=NORTH+['Italian_Emilia.HO','Italian_Lombardy.HO','Italian_Piedmont.HO',
                'Italian_Veneto.HO','Italian_Trentino_Alto_Adige.HO']
CANDIDATES={'Toscana TSI':['Tuscany_TSI.DG'],'Norte italiano':NORTH,'Norte italiano regional':REGIONAL}
HOLDOUTS={
 'Galicia':('Iberian',['Spanish_Galicia.HO','IberiaV66_Galicia']),
 'Andalucia':('Iberian',['Spanish_Andalucia.HO']),
 'Extremadura':('Iberian',['Spanish_Extremadura.HO','IberiaV66_Extremadura']),
 'Valencia':('Iberian',['Spanish_Valencia.HO','IberiaV66_Valencia']),
 'Castilla y Leon':('Iberian',['Spanish_Castilla_y_Leon.HO','IberiaV66_Castilla_y_Leon']),
 'Turkish Jewish':('Jewish',['Turkish_Jew.HO']),
 'Libyan Jewish':('Jewish',['Libyan_Jew.HO','Jew_Libyan.HO']),
 'Moroccan Jewish':('Jewish',['Moroccan_Jew.HO','Jew_Moroccan.HO']),
 'Tunisian Jewish':('Jewish',['Tunisian_Jew.HO']),
 'Iranian Jewish':('Jewish',['Iranian_Jew.HO']),
 'Iraqi Jewish':('Jewish',['Iraqi_Jew.HO','Jew_Iraqi.DG']),
 'Georgian Jewish':('Jewish',['Georgian_Jew.HO']),
 **{name:('Italian',[p]) for name,p in zip(['Emilia','Lombardy','Piedmont','Veneto','Trentino'],REGIONAL[2:])}}


def evaluate(panel):
    rows=[]
    for held,(kind,pops) in HOLDOUTS.items():
        cols=[panel.index[p] for p in pops]
        n=sum(panel.catalog_by_id[p]['n'] for p in pops)
        a=panel.z['ac'][:,cols].sum(1,dtype=float)
        called=panel.z['called'][:,cols].sum(1,dtype=float)
        common=(called/n>=.8)&(panel.z['map_morgans']>0)
        common&=~np.isin(np.char.add(panel.z['a1'],panel.z['a2']),['AT','TA','CG','GC'])
        training=[]
        for candidate,italians in CANDIDATES.items():
            src=deepcopy(json.loads((panel.folder/'modelo_v112_historico.json').read_text())['sources'])
            next(s for s in src if s['label']=='Península Itálica & Mediterrâneo')['populations']=italians.copy()
            for s in src:s['populations']=[p for p in s['populations'] if p not in pops]
            src=[s for s in src if s['populations']]
            P,C,_=panel.frequencies(src)
            common&=(C>=.8).all(1)
            training.append((candidate,src,P))
        for candidate,src,P in training:
            P=P[common];aa=a[common];bb=2*called[common]-aa
            def fun(w):
                f=P@w;return -np.mean(aa*np.log(f)+bb*np.log1p(-f))
            def jac(w):
                f=P@w;return -(P.T@(aa/f-bb/(1-f)))/len(P)
            k=len(src);fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,
                constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},
                options={'ftol':1e-10,'maxiter':200})
            if not fit.success:raise RuntimeError(fit.message)
            values={s['label']:float(w*100) for s,w in zip(src,fit.x)}
            rows.append(dict(candidate=candidate,held_out=held,kind=kind,excluded_populations=pops,
                n=n,snps=int(common.sum()),training_sources=src,weights=values))
    summary=[]
    for candidate in CANDIDATES:
        means={kind:float(np.mean([r['weights']['Península Itálica & Mediterrâneo']
            for r in rows if r['candidate']==candidate and r['kind']==kind])) for kind in ['Iberian','Jewish','Italian']}
        summary.append(dict(candidate=candidate,mean_italian_weight_by_holdout=means))
    return dict(method='Whole-family-held-out population-mean independent-locus likelihood; descriptive reference comparison, not individual HMM error or genealogical validation',
        interpretation='Lower off-target Italian weights also accompany lower retained Italian weights. This is a geographic reference restriction, not proof of superior individual ancestry accuracy.',
        panel_sha256=panel.manifest['panel_sha256'],candidates=CANDIDATES,summary=summary,rows=rows)


if __name__=='__main__':
    print(json.dumps(evaluate(Panel(Path(__file__).resolve().parents[1]/'referencias')),ensure_ascii=False,indent=2))
