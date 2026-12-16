"""Audit actual Jewish references against nearby held-out population means.

Run: python scripts/audit_jewish_references.py > referencias/auditoria_judaica.json
No personal RAW, commercial percentage, expected ancestry total or cap is used.
A whole evaluated population is removed from training in every scenario. Shared
markers are identical within each comparison. These conditional weights are not
false-positive rates or genealogical accuracy measurements.
"""
from copy import deepcopy
from pathlib import Path
import json,sys,numpy as np
from scipy.optimize import minimize
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ancestralidade import Panel
root=Path(__file__).resolve().parents[1];p=Panel(root/'referencias')
# Preserve the v1.8 historical audit recipe offline. These Druze-containing
# controls are never offered by the active app or its current presets.
from ancestralidade import levantine_comparison_source
baseline=deepcopy(json.loads((p.folder/'modelo_v112_historico.json').read_text())['sources'])
next(s for s in baseline if s['label']=='Península Itálica & Mediterrâneo')['populations']=['Italian_Calabria.HO','Sicilian.HO']
for s in baseline:
    if s['label']=='Ibérico':
        s['populations']=[x for x in s['populations'] if not x.startswith(('Spanish_Baleares','Spanish_Eivissa','Spanish_Mallorca','Spanish_Menorca')) and x not in {'IberiaV66_Castilla_la_Mancha','IberiaV66_Catalonia','IberiaV66_Murcia','IberiaV66_Valencia'}]
    if s['label']=='Judeu Sefardita/Mizharim':
        s['populations']=['Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO','Moroccan_Jew.HO','Tunisian_Jew.HO']
historical=deepcopy(baseline)
next(s for s in historical if s['label']=='Judeu Sefardita/Mizharim')['populations']=['Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO','Moroccan_Jew.HO','Tunisian_Jew.HO','Druze.HO']
variants=[('Pool histórico com Druze',historical),('Somente referências judaicas',baseline),
          ('Judaicas e comparação levantina',deepcopy(baseline)+[levantine_comparison_source()])]
holdouts=['Spanish_Andalucia.HO','Spanish_Galicia.HO','Spanish_Extremadura.HO','Spanish_Valencia.HO','Sicilian.HO','Italian_Calabria.HO','Italian_North.HO','French.HO','Greek.HO','Druze.HO','Turkish_Jew.HO','Libyan_Jew.HO','Moroccan_Jew.HO','Tunisian_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO']
rows=[]
for held in holdouts:
 n=p.catalog_by_id[held]['n'];idx=p.index[held];training=[]
 for name,src in variants:
  s=deepcopy(src)
  for r in s:r['populations']=[x for x in r['populations'] if x!=held]
  s=[r for r in s if r['populations']]
  P,C,_=p.frequencies(s);training.append((name,s,P,C))
 mask=(p.z['called'][:,idx]/n>=.8)&(p.z['map_morgans']>0)
 for _,_,_,C in training:mask&=(C>=.8).all(1)
 ids=np.flatnonzero(mask);a=p.z['ac'][ids,idx].astype(float);b=2*p.z['called'][ids,idx]-a
 for name,src,P,C in training:
  P=P[ids]
  def fun(w):
   f=P@w;return -np.mean(a*np.log(f)+b*np.log1p(-f))
  def jac(w):
   f=P@w;return -(P.T@(a/f-b/(1-f)))/len(P)
  k=len(src);fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},options={'ftol':1e-10,'maxiter':200})
  if not fit.success:raise ValueError(fit.message)
  values={s['label']:round(float(v*100),4) for s,v in zip(src,fit.x)}
  rows.append(dict(population=held,variant=name,n=n,snps=len(ids),ashkenazi=values.get('Judeu Ashkenazi',0),sephardic_mizrahi=values.get('Judeu Sefardita/Mizharim',0),values=values))
 print(held,[(r['variant'],r['ashkenazi'],r['sephardic_mizrahi']) for r in rows[-3:]],flush=True,file=sys.stderr)
result=dict(method='Leave-one-population-out independent-allele likelihood; reference discrimination, not HMM accuracy or personal Jewish ancestry validation',panel_sha256=p.manifest['panel_sha256'],rows=rows)
print(json.dumps(result,ensure_ascii=False,indent=2))
