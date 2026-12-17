"""Public reference-only comparison; no personal RAW or ancestry targets.

Whole held-out population families (including HO/DG aliases) are removed before
fitting. Population-mean conditional weights are descriptive, not individual
HMM false-positive rates. All candidates use the same loci within each target.
"""
from copy import deepcopy
from pathlib import Path
import hashlib,json,sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ancestralidade import Panel,BRAZIL_RECENT,SEPHARDIC_MENA_EUROPE_LABEL,SEPHARDIC_MENA_EUROPE_POPULATIONS

CANDIDATES={
    'Amplo 36':SEPHARDIC_MENA_EUROPE_POPULATIONS,
    'Turquia e Bulgaria 14':['Turkish_Jew.HO','Sephardic_Bulgaria_GSE21478'],
    'Turquia 8':['Turkish_Jew.HO'],
    'Bulgaria 6':['Sephardic_Bulgaria_GSE21478'],
}
HOLDOUTS={
    'Galicia':('Iberian',['Spanish_Galicia.HO','IberiaV66_Galicia']),
    'Andalucia':('Iberian',['Spanish_Andalucia.HO']),
    'Extremadura':('Iberian',['Spanish_Extremadura.HO','IberiaV66_Extremadura']),
    'North Italy':('Italian',['Italian_North.HO','Italian_North_Additional.DG']),
    'Campania':('Italian',['Italian_Campania.HO']),
    **{p:('Italian',[p]) for p in ['Italian_Emilia.HO','Italian_Lombardy.HO','Italian_Piedmont.HO',
        'Italian_Veneto.HO','Italian_Trentino_Alto_Adige.HO','Italian_Calabria.HO','Sicilian.HO','Tuscany_TSI.DG']},
    'Libyan Jewish':('Jewish',['Libyan_Jew.HO','Jew_Libyan.HO']),
    'Moroccan Jewish':('Jewish',['Moroccan_Jew.HO','Jew_Moroccan.HO']),
    'Tunisian Jewish':('Jewish',['Tunisian_Jew.HO']),
}

def evaluate(panel):
    rows=[]
    for held,(kind,pops) in HOLDOUTS.items():
        cols=[panel.index[p] for p in pops]
        n=sum(panel.catalog_by_id[p]['n'] for p in pops)
        ac=panel.z['ac'][:,cols].sum(1,dtype=float)
        called=panel.z['called'][:,cols].sum(1,dtype=float)
        common=(called/n>=.8)&(panel.z['map_morgans']>0)
        common&=~np.isin(np.char.add(panel.z['a1'],panel.z['a2']),['AT','TA','CG','GC'])
        training=[]
        for candidate,cohorts in CANDIDATES.items():
            src=deepcopy(json.loads((panel.folder/'modelo_v115_historico.json').read_text())['sources'])
            next(s for s in src if s['label']==SEPHARDIC_MENA_EUROPE_LABEL)['populations']=cohorts.copy()
            group=next(s for s in src if s['label']==SEPHARDIC_MENA_EUROPE_LABEL)
            group.pop('optional_populations',None)
            if candidate=='Turquia e Bulgaria 14':
                group['optional_populations']=['Sephardic_Bulgaria_GSE21478']
            for s in src:s['populations']=[p for p in s['populations'] if p not in pops]
            src=[s for s in src if s['populations']]
            P,C,_=panel.frequencies(src)
            common&=(C>=.8).all(1)
            training.append((candidate,src,P))
        for candidate,src,P in training:
            PP=P[common];a=ac[common];b=2*called[common]-a
            def fun(w):
                f=PP@w;return -np.mean(a*np.log(f)+b*np.log1p(-f))
            def jac(w):
                f=PP@w;return -(PP.T@(a/f-b/(1-f)))/len(PP)
            k=len(src);fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,
                constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},
                options={'ftol':1e-10,'maxiter':200})
            if not fit.success:raise RuntimeError(fit.message)
            rows.append(dict(candidate=candidate,held_out=held,kind=kind,excluded_populations=pops,
                n=n,snps=int(common.sum()),loci_sha256=hashlib.sha256(np.flatnonzero(common).astype('<i8').tobytes()).hexdigest(),
                training_sources=src,weights={s['label']:float(w*100) for s,w in zip(src,fit.x)}))
    summary=[]
    for candidate in CANDIDATES:
        summary.append(dict(candidate=candidate,mean_sephardic_weight_by_holdout={kind:float(np.mean([
            r['weights'][SEPHARDIC_MENA_EUROPE_LABEL] for r in rows if r['candidate']==candidate and r['kind']==kind]))
            for kind in ['Iberian','Italian','Jewish']}))
    return dict(method=__doc__,panel_sha256=panel.manifest['panel_sha256'],candidates=CANDIDATES,
        interpretation='Reducing reference numbers is not a coefficient prior. Do not interpret lower cross-assignment as validated ancestry accuracy. Regional Jewish holdouts differ from the reduced training cohorts.',
        summary=summary,rows=rows)

if __name__=='__main__':
    print(json.dumps(evaluate(Panel(Path(__file__).resolve().parents[1]/'referencias')),ensure_ascii=False,indent=2))
