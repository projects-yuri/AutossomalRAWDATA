from pathlib import Path
from copy import deepcopy
import json,sys,hashlib
import numpy as np
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from ancestralidade import Panel,BRAZIL_CONTROLLED,source

def main():
    p=Panel(ROOT/'referencias')
    baseline=json.loads((p.folder/'modelo_v1252_historico.json').read_text())['models'][BRAZIL_CONTROLLED]
    french={'French general':['French.HO'],'French Brittany':['French_Brittany.HO']}
    italian={'previous':['Italian_Lombardy.HO','Italian_Campania.HO'],
             'Emilia':['Italian_Emilia.HO'],
             'Lombardy Emilia':['Italian_Lombardy.HO','Italian_Emilia.HO'],
             'Tuscany8':['Tuscany_Controlled8.DG']}
    targets={'Galicia':['Spanish_Galicia.HO','IberiaV66_Galicia'],
             'Andalucia':['Spanish_Andalucia.HO'],
             'German':['German_GSE73996'],'Czech':['Czech.HO'],
             'North Italy':['Italian_North.HO','Italian_North_Additional.DG'],
             'Emilia':['Italian_Emilia.HO'],'Campania':['Italian_Campania.HO'],
             'Lombardy':['Italian_Lombardy.HO'],'French general':['French.HO'],
             'French Brittany':['French_Brittany.HO']}
    rows=[]
    for target,pops in targets.items():
     cols=[p.index[x] for x in pops];n=sum(p.catalog_by_id[x]['n'] for x in pops)
     a=p.z['ac'][:,cols].sum(1,dtype=float);called=p.z['called'][:,cols].sum(1,dtype=float)
     excluded=set(pops);excluded.update(x['id'] for x in p.catalog if x.get('subset_of') in excluded)
     common=(called/n>=.8)&(p.z['map_morgans']>0)
     common&=~np.isin(np.char.add(p.z['a1'],p.z['a2']),['AT','TA','CG','GC'])
     candidates=[]
     for fn,fp in french.items():
      for it,ip in italian.items():
       sources=deepcopy(baseline)
       next(s for s in sources if s['label']=='Península Itálica & Mediterrâneo')['populations']=ip.copy()
       sources.insert(2,source('França',fp,'Europeu'))
       for s in sources:
        s['populations']=[x for x in s['populations'] if x not in excluded]
        if 'optional_populations' in s:
         s['optional_populations']=[x for x in s['optional_populations'] if x not in excluded]
         if not s['optional_populations'] or set(s['optional_populations'])==set(s['populations']):s.pop('optional_populations')
       sources=[s for s in sources if s['populations']]
       P,C,_=p.frequencies(sources);common&=(C>=.8).all(1)
       candidates.append((fn,it,sources,P))
     for fn,it,sources,P in candidates:
      pp=P[common];aa=a[common];bb=2*called[common]-aa;k=len(sources)
      def fun(w):
       f=pp@w;return -np.mean(aa*np.log(f)+bb*np.log1p(-f))
      def jac(w):
       f=pp@w;return -(pp.T@(aa/f-bb/(1-f)))/len(pp)
      fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,
        constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},options={'ftol':1e-10,'maxiter':300})
      if not fit.success:raise RuntimeError(fit.message)
      rows.append(dict(target=target,french=fn,italian=it,snps=int(common.sum()),
        loci_sha256=hashlib.sha256(np.flatnonzero(common).astype('<i8').tobytes()).hexdigest(),
        excluded=sorted(excluded),training_sources=sources,weights={s['label']:float(w*100) for s,w in zip(sources,fit.x)}))
    def counts(pop):
     j=p.index[pop];return p.z['ac'][:,j].astype(float),2*p.z['called'][:,j].astype(float),p.catalog_by_id[pop]['n']
    metrics=[]
    metric_common=(p.z['map_morgans']>0)&~np.isin(np.char.add(p.z['a1'],p.z['a2']),['AT','TA','CG','GC'])
    for pop in ['French.HO','French_Brittany.HO','German_GSE73996','Czech.HO']:
     aa,nn,individuals=counts(pop);metric_common&=(nn/(2*individuals)>=.8)
    for french_pop in ['French.HO','French_Brittany.HO']:
     for german in ['German_GSE73996','Czech.HO']:
      a,n,na=counts(french_pop);b,m,nb=counts(german)
      ok=metric_common
      x=a[ok]/n[ok];y=b[ok]/m[ok];nn=n[ok];mm=m[ok]
      num=(x-y)**2-x*(1-x)/(nn-1)-y*(1-y)/(mm-1)
      den=x*(1-y)+y*(1-x)
      metrics.append(dict(french=french_pop,comparison=german,snps=int(ok.sum()),hudson_fst=float(num.sum()/den.sum())))
    out=dict(method='Public mean-reference holdouts and finite-sample reference dissimilarity; no private RAW or desired percentages',
     panel_sha256=p.manifest['panel_sha256'],rows=rows,reference_dissimilarity=metrics,
     interpretation='Conditional frequency controls, not HMM accuracy or pure national ancestry. Coefficients for omitted sources are absent, not zero. All candidates share loci within a held-out target.')
    (ROOT/'referencias/auditoria_franca_italia_v126.json').write_text(json.dumps(out,ensure_ascii=False,indent=2))
    print('FST',metrics,flush=True)
    for fn in french:
     for it in italian:
      chosen=[r for r in rows if r['french']==fn and r['italian']==it]
      print(fn,it,{t:{k:round(next(r for r in chosen if r['target']==t)['weights'].get(k,0),3) for k in ['França','Península Itálica & Mediterrâneo','Judeu Ashkenazi']} for t in ['Galicia','Andalucia','German','Czech','North Italy','Emilia']},flush=True)

if __name__=='__main__':main()
