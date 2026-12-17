"""Intermediate cohort sensitivity on public held-out population means only."""
from copy import deepcopy
from pathlib import Path
import hashlib,json,sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ancestralidade import Panel,BRAZIL_NO_RECENT,SEPHARDIC_MENA_EUROPE_LABEL
JEWISH={
 'Compact 14':['Turkish_Jew.HO','Sephardic_Bulgaria_GSE21478'],
 'Intermediate Morocco 20':['Turkish_Jew.HO','Sephardic_Bulgaria_GSE21478','Moroccan_Jew.HO','Jew_Moroccan.HO'],
 'Intermediate Tunisia 21':['Turkish_Jew.HO','Sephardic_Bulgaria_GSE21478','Tunisian_Jew.HO'],
 'Intermediate Libya 23':['Turkish_Jew.HO','Sephardic_Bulgaria_GSE21478','Libyan_Jew.HO','Jew_Libyan.HO'],
}
NORTH_AFRICAN={'Moroccan 10':['Moroccan.HO'],'Mozabite 21':['Mozabite.HO'],'Moroccan and Mozabite 31':['Moroccan.HO','Mozabite.HO']}
TARGETS={
 'Galicia':['Spanish_Galicia.HO','IberiaV66_Galicia'], 'Andalucia':['Spanish_Andalucia.HO'],
 'Extremadura':['Spanish_Extremadura.HO','IberiaV66_Extremadura'], 'Campania':['Italian_Campania.HO'],
 'Turkish Jewish':['Turkish_Jew.HO'], 'Moroccan Jewish':['Moroccan_Jew.HO','Jew_Moroccan.HO'],
 'Tunisian Jewish':['Tunisian_Jew.HO'], 'Moroccan':['Moroccan.HO'],'Mozabite':['Mozabite.HO'],
}

def evaluate(panel):
 base=json.loads((panel.folder/'modelo_v123_historico.json').read_text())['models'][BRAZIL_NO_RECENT]
 rows=[]
 for target,exclude in TARGETS.items():
  cols=[panel.index[p] for p in exclude];n=sum(panel.catalog_by_id[p]['n'] for p in exclude)
  a=panel.z['ac'][:,cols].sum(1,dtype=float);calls=panel.z['called'][:,cols].sum(1,dtype=float)
  common=(calls/n>=.8)&(panel.z['map_morgans']>0)&~np.isin(np.char.add(panel.z['a1'],panel.z['a2']),['AT','TA','CG','GC'])
  variants=[]
  for jlabel,jpops in JEWISH.items():
   for nlabel,npops in NORTH_AFRICAN.items():
    sources=deepcopy(base)
    for s in sources:
     if s['label']==SEPHARDIC_MENA_EUROPE_LABEL:s['populations']=jpops.copy()
     if s['label']=='Norte da África':s['populations']=npops.copy()
     s['populations']=[p for p in s['populations'] if p not in exclude]
     if 'optional_populations' in s:
      s['optional_populations']=[p for p in s['optional_populations'] if p in s['populations']]
      if set(s['optional_populations'])==set(s['populations']):s.pop('optional_populations')
    sources=[s for s in sources if s['populations']]
    P,C,_=panel.frequencies(sources);common&=(C>=.8).all(1);variants.append((jlabel,nlabel,sources,P))
  for jlabel,nlabel,sources,P in variants:
   pp=P[common];aa=a[common];bb=2*calls[common]-aa;k=len(sources)
   def fun(w):
    f=pp@w;return -np.mean(aa*np.log(f)+bb*np.log1p(-f))
   def jac(w):
    f=pp@w;return -(pp.T@(aa/f-bb/(1-f)))/len(pp)
   fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,
    constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},options={'ftol':1e-10,'maxiter':300})
   if not fit.success:raise RuntimeError(fit.message)
   rows.append(dict(target=target,excluded_populations=exclude,jewish_candidate=jlabel,north_african_candidate=nlabel,
    snps=int(common.sum()),loci_sha256=hashlib.sha256(np.flatnonzero(common).astype('<i8').tobytes()).hexdigest(),
    training_sources=sources,weights={s['label']:float(w*100) for s,w in zip(sources,fit.x)}))
 return dict(method=__doc__,panel_sha256=panel.manifest['panel_sha256'],rows=rows,
  interpretation='All candidates use identical loci within each held-out target; excluded target cohorts are removed from training. Population-mean fits are not individual false-positive rates or a calibration to personal percentages. Intermediate cohorts trade diversity and cross-assignment; no universally optimal North African proxy is established.')

if __name__=='__main__':
 print(json.dumps(evaluate(Panel(Path(__file__).resolve().parents[1]/'referencias')),ensure_ascii=False,indent=2))
