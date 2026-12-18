"""Leave-population-out allele-frequency controls, not HMM accuracy estimates."""
from copy import deepcopy
from pathlib import Path
import hashlib, json, sys
import numpy as np
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from ancestralidade import Panel, BRAZIL_CONTROLLED
from revisao_europeia import expanded_european_sources, conservative_european_sources

HOLDOUTS = {
    'Galicia': ['Spanish_Galicia.HO', 'IberiaV66_Galicia'],
    'Andalucia': ['Spanish_Andalucia.HO'],
    'German': ['German_GSE73996'],
    'Czech': ['Czech.HO'],
    'Northern Italy': ['Italian_North.HO', 'Italian_North_Additional.DG'],
    'Campania': ['Italian_Campania.HO'],
    'Emilia': ['Italian_Emilia.HO'],
    'Toscani in Italia': ['Tuscany_TSI.DG'],
    'Ukrainian Lviv': ['Ukrainian_Lviv.HO'],
    'Ashkenazi': ['Jew_Ashkenazi.HO'],
}


def evaluate(panel):
    baseline = json.loads((panel.folder/'modelo_v1252_historico.json').read_text())['models'][BRAZIL_CONTROLLED]
    variants = [('current',baseline),('expanded_central',expanded_european_sources(baseline)),
                ('balanced_central',expanded_european_sources(baseline,balanced=True)),
                ('restricted_italian',conservative_european_sources(baseline))]
    rows=[]
    for target,populations in HOLDOUTS.items():
        # Also remove every alternate subset of a held-out parent.
        excluded=set(populations)
        excluded.update(p['id'] for p in panel.catalog if p.get('subset_of') in excluded)
        cols=[panel.index[x] for x in populations]
        n=sum(panel.catalog_by_id[x]['n'] for x in populations)
        a=panel.z['ac'][:,cols].sum(1,dtype=float)
        called=panel.z['called'][:,cols].sum(1,dtype=float)
        common=(called/n>=.8)&(panel.z['map_morgans']>0)
        common&=~np.isin(np.char.add(panel.z['a1'],panel.z['a2']),['AT','TA','CG','GC'])
        candidates=[]
        for variant,sources in variants:
            sources=deepcopy(sources)
            for s in sources:
                s['populations']=[p for p in s['populations'] if p not in excluded]
                if 'optional_populations' in s:
                    s['optional_populations']=[p for p in s['optional_populations'] if p not in excluded]
                    if not s['optional_populations'] or set(s['optional_populations'])==set(s['populations']):
                        s.pop('optional_populations')
            sources=[s for s in sources if s['populations']]
            P,C,_=panel.frequencies(sources)
            common&=(C>=.8).all(1)
            candidates.append((variant,sources,P))
        for variant,sources,P in candidates:
            pp=P[common]; aa=a[common]; bb=2*called[common]-aa; k=len(sources)
            def fun(w):
                f=pp@w
                return -np.mean(aa*np.log(f)+bb*np.log1p(-f))
            def jac(w):
                f=pp@w
                return -(pp.T@(aa/f-bb/(1-f)))/len(pp)
            fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,
                         constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},
                         options={'ftol':1e-10,'maxiter':300})
            if not fit.success:
                raise RuntimeError(fit.message)
            rows.append(dict(target=target,excluded=sorted(excluded),variant=variant,
                             snps=int(common.sum()),
                             loci_sha256=hashlib.sha256(np.flatnonzero(common).astype('<i8').tobytes()).hexdigest(),
                             training_sources=sources,
                             weights={s['label']:float(w*100) for s,w in zip(sources,fit.x)}))
    return dict(method=__doc__,panel_sha256=panel.manifest['panel_sha256'],rows=rows,
                interpretation='Public mean-reference cross-assignment only; no personal RAWs, ancestry targets, coefficient caps or validation of the final individual HMM. Holdouts can have sparse coverage or small cohorts. Current and expanded models share loci within each target.')


if __name__=='__main__':
    print(json.dumps(evaluate(Panel(ROOT/'referencias')),ensure_ascii=False,indent=2))
