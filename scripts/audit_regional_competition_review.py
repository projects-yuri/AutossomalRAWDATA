"""Public population-mean holdouts; not individual HMM accuracy or ancestry truth."""
from copy import deepcopy
from pathlib import Path
import hashlib,json,sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ancestralidade import Panel

HOLDOUTS={
 'Galicia':['Spanish_Galicia.HO','IberiaV66_Galicia'],
 'Andalucia':['Spanish_Andalucia.HO'],
 'Extremadura':['Spanish_Extremadura.HO','IberiaV66_Extremadura'],
 'Campania':['Italian_Campania.HO'],
 'Czech':['Czech.HO'],
 'Karitiana':['Karitiana.HO'],
 'Surui':['Surui.HO'],
 'Mandenka':['Mandenka.HO'],
 'Yoruba':['Yoruba.HO','YRI.HO'],
 'Turkish Jewish':['Turkish_Jew.HO'],
}

def evaluate(panel):
 old=json.loads((panel.folder/'modelo_v122_historico.json').read_text())['models']
 rows=[]
 for target,excluded in HOLDOUTS.items():
  cols=[panel.index[x] for x in excluded]
  n=sum(panel.catalog_by_id[x]['n'] for x in excluded)
  a=panel.z['ac'][:,cols].sum(1,dtype=float)
  called=panel.z['called'][:,cols].sum(1,dtype=float)
  common=(called/n>=.8)&(panel.z['map_morgans']>0)
  common&=~np.isin(np.char.add(panel.z['a1'],panel.z['a2']),['AT','TA','CG','GC'])
  variants=[]
  for version,models in [('1.22.0',old),('1.23.0',json.loads((panel.folder/'modelo_v123_historico.json').read_text())['models'])]:
   for model,sources in models.items():
    sources=deepcopy(sources)
    for s in sources:
     s['populations']=[p for p in s['populations'] if p not in excluded]
     if 'optional_populations' in s:
      s['optional_populations']=[p for p in s['optional_populations'] if p not in excluded]
      if set(s['optional_populations'])==set(s['populations']):s.pop('optional_populations')
    sources=[s for s in sources if s['populations']]
    P,C,_=panel.frequencies(sources)
    common&=(C>=.8).all(1)
    variants.append((version,model,sources,P))
  for version,model,sources,P in variants:
   pp=P[common];aa=a[common];bb=2*called[common]-aa;k=len(sources)
   def fun(w):
    f=pp@w;return -np.mean(aa*np.log(f)+bb*np.log1p(-f))
   def jac(w):
    f=pp@w;return -(pp.T@(aa/f-bb/(1-f)))/len(pp)
   fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,
    constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},options={'ftol':1e-10,'maxiter':300})
   if not fit.success:raise RuntimeError(fit.message)
   rows.append(dict(target=target,excluded=excluded,version=version,model=model,snps=int(common.sum()),
    loci_sha256=hashlib.sha256(np.flatnonzero(common).astype('<i8').tobytes()).hexdigest(),
    training_sources=sources,weights={s['label']:float(w*100) for s,w in zip(sources,fit.x)}))
 return dict(method=__doc__,panel_sha256=panel.manifest['panel_sha256'],rows=rows,
  interpretation='Conditional mean-reference cross-assignment only. No personal RAWs or expected percentages. Do not treat another calculator as ground truth, cap Ashkenazi weights, or equate smaller weights with improved accuracy. All versions/models share loci within each held-out target.')

if __name__=='__main__':
 print(json.dumps(evaluate(Panel(Path(__file__).resolve().parents[1]/'referencias')),ensure_ascii=False,indent=2))
